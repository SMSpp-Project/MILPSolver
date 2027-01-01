/*--------------------------------------------------------------------------*/
/*---------------------------- File MILPSolver.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the MILPSolver class, which implements parts of the
 * Solver concept for MILP solvers. The class does not directly provide
 * solving capabilities, but rather a first layer for analysing a "MILP
 * Block" and constructing/maintaining a standard "sparse matrix as a vector
 * of doubles + two vectors of int, plus vectors for costs, bounds and
 * lhs/rhs of constraints" representation of the problem. This is thought to
 * be used as an input for derived classes that use it to provide actual
 * solving capabilities.
 *
 * However, MILPSolver is also engineered to be able to be used in isolation
 * (that is, it is not an abstract class) for just keeping up the standard
 * "sparse matrix as a vector of doubles + two vectors of int, plus vectors
 * for costs, bounds and lhs/rhs of constraints" representation of the
 * problem.
 *
 * \author Enrico Calandrini \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Niccolo' Iardella \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Enrico Calandrini, Antonio Frangioni,
 *                   Niccolo' Iardella, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __MILPSolver
 #define __MILPSolver /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <Block.h>

#include <CDASolver.h>

#include <ColVariable.h>

#include <ConeConstraint.h>

#include <FRealObjective.h>

#include <FRowConstraint.h>

#include <LinearFunction.h>

#include <OneVarConstraint.h>

#include <QuadFunction.h>

#include <algorithm>

#include <array>

#include <atomic>

#include <chrono>

#include <cmath>

#include <cstddef>

#include <functional>

#include <limits>

#include <map>

#include <mutex>

#include <span>

#include <stdexcept>

#include <type_traits>

#include <typeinfo>

#include <unordered_map>

#include <unordered_set>

#include <utility>

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*------------------------- CLASS MILPSolverState --------------------------*/
/*--------------------------------------------------------------------------*/
/// the statuses of the columns and of the rows of a back-end of MILPSolver
/** The State that a :MILPSolver gives [see MILPSolver::get_State()] so that
 * a solve of a problem with the same columns and rows (the same one with
 * other bounds, say, or a copy of it) starts where its last solve ended: the
 * basis of a simplex method (GRBMILPSolver, CPXMILPSolver, HiGHSMILPSolver
 * on an LP), or the working set of an active-set method (DAQPMILPSolver),
 * one status per column and one per row of the model of the back-end, in
 * its own codes, together with the bounds of the columns that are in the
 * solver only [see MILPSolver::write_col_bounds()]. The State is only good
 * for the back-end that has given it, whose classname() it carries, and
 * the back-ends ignore any other. */

class MILPSolverState : public State
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING THE STATE ---------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: an empty State, to be filled or deserialize()-d
 MILPSolverState( void ) : State() {}

 /// destructor: does nothing
 ~MILPSolverState() override = default;

/*--------------------------------------------------------------------------*/
/*-------- METHODS DESCRIBING THE BEHAVIOR OF THE STATE --------------------*/
/*--------------------------------------------------------------------------*/

 /// read the State from the given netCDF::NcGroup
 /** The format is that of serialize(). */

 void deserialize( const netCDF::NcGroup & group ) override;

 /// write the State into the given netCDF::NcGroup
 /** Besides what State::serialize() writes, the group has the attribute
  * "MILPS_Solver" with the classname() of the back-end, the dimensions
  * "MILPS_NumCol" and "MILPS_NumRow" and the variables "MILPS_ColStat",
  * indexed over the first, and "MILPS_RowStat", indexed over the second,
  * both of type netCDF::NcInt, with the statuses (a variable whose
  * dimension is 0 is not there); if there are bounds in the solver only,
  * the dimension "MILPS_NumBnd" and the variables "MILPS_BndCol", of type
  * netCDF::NcInt, "MILPS_BndLB" and "MILPS_BndUB", of type
  * netCDF::NcDouble, indexed over it, with the columns and their bounds. */

 void serialize( netCDF::NcGroup & group ) const override;

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 std::string solver;           ///< the classname() of the back-end
 std::vector< int > col_stat;  ///< the statuses of the columns
 std::vector< int > row_stat;  ///< the statuses of the rows

 /// the columns with bounds in the solver only [see
 /// MILPSolver::write_col_bounds()], with their lower and upper ones
 std::vector< int > bnd_col;
 std::vector< double > bnd_lb;  ///< the lower bounds of bnd_col
 std::vector< double > bnd_ub;  ///< the upper bounds of bnd_col

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 /// print a short description of the State
 void print( std::ostream & output ) const override {
  output << "MILPSolverState [" << this << "] of " << solver << " with "
	 << col_stat.size() << " columns and " << row_stat.size() << " rows";
  }

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( MILPSolverState ) )

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS MILPSolver -------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// base class for solving MILP problems.
/** The MILPSolver class derives from Solver and extends the interface of
 * the base class to be able to efficiently handle MILP problems. This class
 * alone does not solve problems, but it serves as base class to other
 * solvers, to be implemented in derived classes. Nonetheless it can be used
 * by itself wherever a description of the MILP problem in matricial form is
 * needed.
 *
 * In fact, since LP is a special case of MILP and therefore MILP solvers
 * necessarily need to have LP solving capabilities,  MILPSolver derives
 * from CDASolver and implements the interface for obtaining dual solutions
 * as well, although this can of course only used when no integer variables
 * are present.
 *
 * The MILPSolver can be registered to any kind of Block (assuming that it
 * contains a MILP formulation) and it generates a collection of vectors
 * that describes the MILP problem in the usual form "sparse matrix as a
 * vector of doubles + two vectors of int, plus vectors for costs, bounds
 * and lhs/rhs of constraints". This makes it easy to construct derived
 * classes that interface with standard solvers.
 *
 * The main thing that this class has to take care is the correspondence
 * between the Constraints and Variables of the Block and the constraint
 * matrix. The correspondence is built via set_Block(), that conducts a
 * Breadth First Search, scanning the Block and all its children, if any,
 * populating the vectors needed to define the MILP problem.
 *
 * Following the Block structure we build the constraint matrix in two
 * steps:
 *
 * 1. We build the static part, i.e., the part of the rows (Constraints)
 *    and columns (Variables) that is not going to be deleted for all the
 *    lifecycle of the problem.
 *
 * 2. Then, the dynamic part, i.e., the part of the rows (Constraints) and
 *    columns (Variables) that can potentially change or stop existing.
 *
 * A Variable in a row or in the Objective that is not a column of the
 * problem, i.e., one of a Block out of the tree of the Solver or of a
 * sub-Block given to Solver::set_excluded_blocks(), enters the problem as a
 * constant at its current value [see Solver::compute()]: its terms go in
 * the constant of the Objective and shift the sides of the rows, and
 * compute( true ) loads the problem again if its value has changed since
 * it was loaded. A Modification of such a row or Objective, or one bringing
 * such a Variable into a row or into the Objective, has the problem loaded
 * again too. Such a Variable in a quadratic row, in the off-diagonal part
 * of a quadratic Objective or in a ConeConstraint is not supported, and the
 * load throws std::invalid_argument.
 *
 * After set_Block() has been called, the constraint matrix is assumed to
 * have all the information needed from the Block to solve the problem.
 * The information can be retrieved by a library of getters. The methods
 * compute(), get_var_solution() and new_var_solution(), derived from the
 * Solver class, do nothing and should be implemented by derived classes.
 *
 * The derived classes implement get_var_solution(), get_dual_solution() and
 * the two methods of the directions with write_var_solution() and
 * write_dual_solution(), to which they hand the Configuration they are
 * given: a SimpleConfiguration< std::vector< int > > listing sub-Blocks of
 * the Block, and -1 for the Block itself, or the "meta" Configuration that
 * names Blocks by classname() [see Solver::get_var_solution()], has only
 * that part of the solution written, any other Configuration all of it [see
 * write_var_solution()].
 *
 * The class defines also an interface that the derived classes should
 * implement to support Modification. The method process_modifications() is
 * already implemented and it is the one that dispatches the Modifications
 * to the other methods accordingly. Provided that the derived classes
 * properly implement the virtual methods for handling the individual kinds
 * of Modification a(n admittedly, rather rough on that it processes each
 * Modification individually without any attempt at optimizing the sequence
 * and reducing the operations on the MILP problem) complete solution for
 * handling the Modification is obtained.
 *
 * This class has no case for a specific derived class: what a back-end
 * cannot do in the general way is handled by the back-end itself, by
 * answering the virtual methods that ask for it, so that the others are not
 * affected. For instance, a back-end that is not reliable on a problem
 * changed in place returns true from reload_on_modification(), and
 * process_modifications() then loads the whole problem again rather than
 * changing it Modification by Modification.
 *
 * Note that it is generally assumed that the "sparse matrix as a vector of
 * doubles + two vectors of int, plus vectors for costs, bounds and lhs/rhs
 * of constraints" representation of the MILP problem is only useful when
 * initialising the actual MILP solver in derived classes, and can be
 * deleted right after that: any change in the formulation should directly
 * happen in the solver internal representation. However, MILPSolver still
 * has a role at least in keeping updated the dictionaries that map the
 * [Col]Variable and [FRow]Constraint of the Block into the columns and
 * rows of the coefficient matrix and back. Furthermore, MILPSolver is also
 * engineered to be able to be used in isolation (that is, it is not an
 * abstract class) for just keeping up the standard matrix-based
 * representation of the MILP. For this reason, it is possible to freely
 * choose which parts of the matrix-based representation will be discarded
 * after that the problem has been loaded in the underlying solver (if any)
 * and which ones will rather be kept, and properly updated. */

class MILPSolver : public CDASolver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// enum for int parameters
 enum int_par_type_MILP {
  /// whether a reduced cost that cannot be written is an error
  /**< The reduced cost of a column is written as the dual of one of its
   * OneVarConstraint [see write_dual_solution()]. If this is nonzero,
   * write_dual_solution() throws std::logic_error when it cannot be: a
   * fixed column with a nonzero value and no OneVarConstraint whose two
   * sides are that value, or a column that is not fixed, has no
   * OneVarConstraint and has a finite nonzero bound; with 0, that reduced
   * cost is lost. The default is 0. */
  intThrowReducedCostException = intLastParCDAS ,
  /// whether the rows and the columns are given names in the back-end
  /**< If nonzero, load_problem() makes a name for each row and each column
   * (out of the name of the group of Constraint or of Variable it comes
   * from, and of its position in it) and gives it to the back-end, so that
   * the file of strOutputFile and the log of the back-end can be read; this
   * costs some memory and time when the problem is loaded, which 0 saves.
   * CPXMILPSolver, GRBMILPSolver, SCIPMILPSolver, HiGHSMILPSolver and
   * MOSEKMILPSolver use it, the others ignore it. The default is 1. */
  intUseCustomNames ,
  /// Relax [M]ILP by removing integrality constraints for integer variables
  /**< Controls how the integrality of integer Variable is treated. Three
   * semantics are supported:
   *
   * - intRelaxIntVars == 0 [default]: the problem is solved as a MILP, with
   *   integer Variable kept integer.
   *
   * - intRelaxIntVars == 1: the problem is solved as its continuous
   *   relaxation: the integer Variable are given to the Solver as
   *   continuous ones, so that the model has no integer column and it is
   *   solved as an LP (or QP), as a problem without integer Variable
   *   would be. No cut callback is installed and no cut is separated,
   *   whatever intCutSepPar is: for the relaxation of a Block with
   *   dynamic Constraint, see intRelaxIntVars == 2.
   *
   * - intRelaxIntVars == 2: the problem is solved as a pure LP with an
   *   explicit user-cut separation loop driven by MILPSolver. After each
   *   LP solve, the Block's generate_dynamic_constraints() is called and,
   *   if any new dynamic Constraint is added, the LP is re-solved; the
   *   loop terminates when no new constraint is generated or
   *   intMaxCutPasses rounds have been performed. A solve that ends with
   *   kLowPrecision (a solution with no proof of optimality) goes on with
   *   the loop as a kOK one does, its solution being the point to
   *   separate, and the loop returns the status of its last solve; how
   *   small a violation is still cut is up to the separator of the Block
   *   (e.g., its BlockConfig). This mode does *not*
   *   install the MIP cut callback (which would not fire on a pure LP
   *   solve) and is therefore the only one suitable for getting the LP
   *   relaxation value of a Block with non-trivial dynamic constraints
   *   when the underlying Solver does not natively support user-cut
   *   separation on continuous problems. */
  intRelaxIntVars ,
  /// whether a column may have at most one OneVarConstraint
  /**< If nonzero, a column with more than one active OneVarConstraint makes
   * load_problem() throw std::logic_error, and so does a new
   * OneVarConstraint on a column that already has one; with 0, the bounds
   * given to the back-end are the intersection of all the active ones. It
   * is a check of the model, of no effect on the solve. The default is 0. */
  intSingleBound ,
  /// accepted and of no effect
  /**< Every :MILPSolver processes the Modification of the rows; the
   * parameter is accepted only so that the configurations that set it are
   * not refused. The default is 1. */
  intConsModification ,
  /// parameter for deciding if/when cut separation is done
  /**< If > 0, the Solver may perform user-cut and/or lazy-constraint
   * separation during compute(), calling generate_dynamic_constraints()
   * on the attached Block. The specific bit-coded semantics (which
   * sub-events fire the separation, when in the search tree, ...) is
   * defined by the derived class; the base class only inspects whether
   * the value is non-zero: if it is, compute() holds the Block under a
   * write lock() for its full duration (since the cut callback may modify
   * the Block), as it does with intRelaxIntVars == 2 or dblKKTTol > 0;
   * otherwise compute() only acquires a read_lock() for the duration of
   * process_modifications() and then releases it. The separation loop of
   * intRelaxIntVars == 2 (see) does not depend on intCutSepPar: it is
   * executed whenever intRelaxIntVars == 2, whatever this value is.
   *
   * The dynamic Constraint that the Block adds while the callback of the
   * derived class separates are given to the back-end as user cuts or
   * lazy constraints of that solve, and do not become rows of the model
   * as long as the following solves separate lazy constraints: they are
   * kept in a pool that the callback gives back when they are violated
   * [see separate_in_callback()]. */
  intCutSepPar ,
  /// maximum number of LP cut separation passes (when intRelaxIntVars == 2)
  /**< Caps the number of "solve LP - separate user cuts - re-solve"
   * iterations performed by the base compute() when intRelaxIntVars == 2.
   * Defaults to 1000. Increase if the separator is known to require very
   * many passes to converge; reduce to limit the time spent in the
   * separation loop when fast (possibly weaker) bounds are acceptable.
   * Since the count includes the first solve, 1 means that no Constraint
   * is separated. */
  intMaxCutPasses ,
  /// no longer of any effect, the multipliers of a dual direction are - A' y
  /**< get_dual_direction() writes as the multipliers of the columns those
   * of the ray of the homogeneous system, \f$ - A' y \f$, and not the
   * reduced costs \f$ c - A' y \f$ of a dual point, in which the Objective
   * has a part that a certificate does not have. The parameter is accepted,
   * whatever its value, and has no effect: its name stays only so that the
   * configurations that set it are not refused. */
  intHomogeneousDirection ,
  /// simplex iterations after which a continuous problem goes to the barrier
  /**< If positive, a continuous problem (an LP, or a MILP with
   * intRelaxIntVars != 0) that the simplex method has not solved within
   * this many iterations is solved again by the interior point method of
   * the back-end, with the crossover that the back-end does by default, so
   * that the solution is a basic one and the next solve starts from its
   * basis. It is meant for a sequence of LP that differ little, where the
   * simplex started from the previous basis is usually far faster than any
   * other method, but now and then, after a large change, takes many times
   * the iterations of a solve from scratch, while the interior point method
   * takes about the same time whatever the change. A good value is about
   * twice the iterations of a solve from scratch. The limit of the simplex
   * is the smaller of this and the iteration limit set for the back-end,
   * and the interior point method is not used if the latter is the one that
   * stopped it, nor if it is already the method of the back-end.
   * CPXMILPSolver and GRBMILPSolver use it, HiGHSMILPSolver and
   * MOSEKMILPSolver on an LP only (their QP are not solved by the simplex,
   * and MOSEKMILPSolver only if its optimizer is a simplex one), the others
   * ignore it. The default is 0, i.e., never. */
  intIPMFallback ,
  /// whether the memory of the back-end is freed after each solve of an LP
  /**< If nonzero, after each solve of an LP that ends optimal (or stopped by
   * the cutoff) the Solver keeps the solution, the duals and the basis, and
   * frees the memory that the back-end keeps after a solve: GRBMILPSolver
   * and CPXMILPSolver replace the problem by a copy of itself and give it
   * the kept basis before the next solve, SCIPMILPSolver frees its
   * transformed problem. This lowers the memory of many subproblems that
   * are kept at once, as in a decomposition, by several times; but the next
   * solve no longer has the presolved problem and the factorization of the
   * previous one, and starts from the basis on the original problem (with
   * GUROBI, unless its parameter LPWarmStart is 2), which may take far more
   * iterations. The other Solvers ignore it. The default is 0, i.e., the
   * back-end keeps all it has. */
  intFreeWorkspace ,
  /// at most this many compute() in a row answered by the last optimal basis
  /**< If positive, a compute() on a continuous problem whose last solve has
   * ended optimal, and whose Modification since have changed nothing but
   * the sides of the rows and the bounds of the columns (the fixing of a
   * Variable included), first tries to certify the optimal basis of that
   * solve under the new bounds, without running the back-end [see
   * certify_bounds()]. The basis stays dual feasible, the costs and the
   * matrix being the same; with \f$ x_N \f$ the nonbasic variables at their
   * new bounds, one solve with the factorization the back-end already has
   * gives the new values \f$ x_B = B^{-1} ( b - N x_N ) \f$ of the basic
   * ones, on the delta of the bounds only. If they are within their bounds
   * (up to the primal feasibility tolerance of the back-end) the basis is
   * still optimal, and compute() returns kOK with its solution and its
   * value, the duals being those of the last solve. If not, the value
   * \f$ c x \f$ of the basic solution is still that of the dual solution of
   * the basis, hence a valid lower bound for a minimization (an upper one
   * for a maximization): if it reaches dblUpCutOff (dblLwCutOff when
   * maximizing) compute() returns kCutOff, get_lb() (get_ub()) gives the
   * bound and the dual solution is that of the basis, still feasible;
   * otherwise the back-end solves the problem as usual, from that basis.
   * The value is the number of compute() in a row that may be answered in
   * this way, after which the back-end solves the problem anyway, so that
   * the rounding of the updates does not pile up. HiGHSMILPSolver,
   * GRBMILPSolver and CPXMILPSolver implement it (the last two not with
   * intFreeWorkspace, whose copy of the model has no factorization), the
   * others solve as usual whatever the value is [see get_num_certified()
   * and get_num_solved()]. The default is 0, i.e., never. */
  intCertifyBasis ,
  /// whether a safe bound is computed out of the duals [see get_safe_bound()]
  /**< If nonzero, whenever the solve of a continuous problem (or one with
   * intRelaxIntVars != 0) with linear rows and an Objective whose Function
   * is a convex C05Function returns kOK, compute() writes the solution and
   * the duals in the Block, as for dblKKTTol, and computes out of them a
   * lower bound on the optimal value of a minimization (an upper one of a
   * maximization) that does not depend on the tolerances of the back-end.
   * For the problem written as \f$ \min \{ f(x) : l \leq A x \leq u ,
   * \underline{x} \leq x \leq \overline{x} \} \f$, with \f$ \hat{x} \f$
   * the solution, \f$ g = \nabla f( \hat{x} ) \f$, \f$ \pi \f$ the
   * multipliers of the rows of dblKKTTol, each one set to 0 if its sign
   * points to an infinite side, and \f$ z = g - A^\top \pi \f$, the
   * convexity of f gives, for any feasible x,
   * \f[
   *  f( x ) \geq f( \hat{x} ) - g^\top \hat{x} + \sum_i \min \{ \pi_i
   *  l_i , \pi_i u_i \} + \sum_j \min \{ z_j \underline{x}_j , z_j
   *  \overline{x}_j \}
   * \f]
   * whatever \f$ \hat{x} \f$ and \f$ \pi \f$ are, a term with a zero
   * multiplier being 0; the bound is therefore valid however inexact the
   * solution is, up to the rounding of these sums, and it is \f$ - \infty
   * \f$ as soon as a \f$ z_j \neq 0 \f$ points to an infinite bound, which
   * happens on any variable with no bound on one side (integer or not)
   * unless \f$ z_j \f$ is exactly 0. The bounds \f$ \underline{x} \f$
   * and \f$ \overline{x} \f$ are those of the Block intersected with the
   * ones in the solver only [see write_col_bounds()], and z is computed out
   * of \f$ \pi \f$, the reduced costs of the back-end not being read: the
   * bound is computed also when they do not fit the OneVarConstraint of the
   * Block (one pointing to a bound in the solver only, say), for which
   * write_dual_solution() throws after it has written \f$ \pi \f$. A
   * finite safe bound replaces the get_lb() of a minimization (the get_ub()
   * of a maximization) of GRBMILPSolver, CPXMILPSolver, HiGHSMILPSolver,
   * SCIPMILPSolver and DAQPMILPSolver, which is how a driver such as
   * BranchAndXSolver bounds a node with it [see MILPRelaxationSolver].
   * The default is 0, i.e., no bound is computed and the Block is not
   * written. */
  intSafeBound ,
  /// whether the search of a MIP is kept from a compute() to the next
  /**< If nonzero, a back-end that can keep what a solve of a MIP has learnt
   * (the presolved problem, the open and the pruned nodes of its tree, its
   * solutions) keeps it for the next compute() as long as the Modification
   * since have only changed the Objective, in any way, and restricted the
   * feasible region, e.g., by tightening a bound or a side, fixing a
   * Variable, enforcing or adding a Constraint [see restricts_only()]; any
   * other Modification has the problem loaded again, and the search starts
   * from scratch. It is in force only on a MIP that is solved as such
   * (intRelaxIntVars == 0) with a linear Objective, linear rows and no lazy
   * constraint [see intCutSepPar], and ignored otherwise. Keeping the
   * search switches off in the back-end the reductions that hold for one
   * Objective only (the dual reductions, the restarts, the
   * multi-aggregation of the presolve), the first solve included. A change
   * of the value takes effect at the next compute(), which loads the
   * problem again. SCIPMILPSolver implements it [see keeps_search()], the
   * others ignore it. The default is 1, i.e., the search is kept. */
  intReoptimize ,
  intLastAlgParMILP  ///< 1st allowed new int parameter for derived classes
  };

 /// enum for double parameters
 enum dbl_par_type_MILP {
  /// tolerance for rounding objective coefficients after a removal delta
  /**< When a Variable is removed from a LinearFunction objective and the
   * Modification carries its coefficient delta, the derived Solver adds
   * that delta to the current total objective coefficient. A finite result
   * is rounded to zero if its absolute value is at most
   *
   *   dblObjRemovalTol * max( 1 , abs( old coefficient ) , abs( delta ) ).
   *
   * The default is 1e-12. The value must be finite and nonnegative; zero
   * disables rounding of nonzero residuals. The tolerance applies only to
   * removals carrying a delta, not to additions or coefficient changes.
   * Removals without a delta retain their existing zeroing behaviour.
   * CPXMILPSolver, GRBMILPSolver, SCIPMILPSolver and HiGHSMILPSolver use it.
   * Changing it affects subsequent removals without reloading the model. */
  dblObjRemovalTol = dblLastParCDAS ,
  /// tolerance of the check of the optimality conditions, 0 = no check
  /**< If positive, whenever the solve returns kOK compute() writes the
   * solution in the Block [see get_var_solution() and get_dual_solution()]
   * and checks it against the Block itself, with the convention of the duals
   * of write_dual_solution(). For the problem written as
   * \f$ \min \{ f(x) : l \leq A x \leq u , \underline{x} \leq x \leq
   * \overline{x} \} \f$, where \f$ f \f$ is the sum of the Function of
   * each Objective times its weight in the problem [see
   * Block::get_objective_weight()] (a maximization is checked as the
   * minimization of \f$ - f \f$), with \f$ \pi = - \sigma y \f$ the
   * multipliers of the rows, \f$ y \f$ being their get_dual() and
   * \f$ \sigma \f$ being 1 for a minimization and -1 for a maximization,
   * and
   * \f$ z = \nabla f(x) - A^\top \pi \f$ the ones of the bounds, three
   * residuals are measured (a relaxed row has both sides infinite, as it is
   * free in the back-end, and a Variable that is not a column is a constant
   * in \f$ f \f$ and in the sides):
   *
   * - primal: the largest violation of a row or of a bound (and of the
   *   integrality of an integer Variable in a MIP), each divided by
   *   \f$ \max\{ 1 , | \text{side} | \} \f$;
   *
   * - dual: the largest part of a \f$ \pi_i \f$ or \f$ z_j \f$ whose sign
   *   points to an infinite side or bound, divided by
   *   \f$ \max\{ 1 , \| \nabla f(x) \|_\infty \} \f$;
   *
   * - gap: \f$ \sum_i | \pi_i ( A_i x - b_i ) | + \sum_j | z_j ( x_j -
   *   \beta_j ) | \f$, with \f$ b_i \f$ and \f$ \beta_j \f$ the side
   *   and the bound the sign of the multiplier points to, divided by
   *   \f$ \max\{ 1 , | f(x) | \} \f$; for a convex QP this is the
   *   difference between the primal and the dual value.
   *
   * The dual residual and the gap are only measured on a continuous problem
   * (or with intRelaxIntVars != 0) with linear rows, an Objective whose
   * Function is a C05Function and a Solver that has a dual solution; for a
   * MIP, or when the back-end gives no duals, only the primal residual is.
   * If one of them is larger than the value, compute() returns kError, says
   * which on the log, and the solution can still be read; the residuals of
   * the last check are given by get_kkt_residuals(). Since the solution is
   * written in the Block, compute() holds the Block under a write lock()
   * when the check is on. The default is 0. */
  dblKKTTol ,
  /// integrality tolerance of a MIP
  /**< How far from an integer value an integer Variable may be in a solution
   * of a MIP, i.e., the integrality tolerance of the back-end:
   * CPXPARAM_MIP_Tolerances_Integrality for CPXMILPSolver, IntFeasTol for
   * GRBMILPSolver, mip_feasibility_tolerance for HiGHSMILPSolver and
   * MSK_DPAR_MIO_TOL_ABS_RELAX_INT for MOSEKMILPSolver, each with its range
   * and its default. A Solver whose back-end has no such tolerance, e.g.
   * SCIPMILPSolver, which has a single feasibility tolerance for the rows
   * and for the integrality, keeps the value and does nothing with it, and
   * so do the Solver of continuous problems. The default is that of the
   * back-end where there is one (1e-5 for CPLEX, GUROBI and MOSEK, 1e-6
   * for HiGHS), and 1e-5 otherwise. */
  dblIntFeasTol ,
  /// the largest queue changed in place, relative to the problem
  /**< Only used by a back-end that loads the problem again whole at a
   * Modification and takes the structure changed in place in the arrays
   * [see updates_structure_in_place()]: when the queue of the Modification
   * holds more than dblMaxInPlaceQueue times as many changes as the problem
   * has entries (the nonzeros of the matrix, plus its rows and its
   * columns), the problem is loaded again whole rather than changed one
   * Modification at a time, the two giving the same arrays. A change is a
   * Modification, a group being as many as its sub-Modification, and each
   * Variable of a FunctionModVars counting as one, since the handlers
   * process them one by one. The default is 0.1: on the master problems
   * of a bundle method, the queue after each iteration holds 0.001 to 0.01
   * times as many changes as the entries, and is changed in place at less
   * than half the cost of a load, while the first one, which builds the
   * model, holds 0.5 to 60 times as many, and is loaded again at about
   * half the cost; 0 always loads the problem again, an infinite value
   * never does. */
  dblMaxInPlaceQueue ,
  /// First allowed new double parameter for derived classes
  dblLastAlgParMILP
  };

 /// enum for string parameters
 enum str_par_type_MILP {
  /// the name of the problem in the back-end, "MILPSolver_prob" by default
  strProblemName = strLastParCDAS ,
  /// the file the problem is written to, "" (none) by default
  /**< If not empty, each solve of the back-end first writes the problem it
   * is about to solve in this file, in the format that the back-end infers
   * from the extension (e.g., .lp or .mps); the file is written again at
   * each solve, hence it holds the last one, e.g., the last pass of the
   * loop of intRelaxIntVars == 2. HiGHSMILPSolver drops what follows the
   * first '.' of the name and writes an .lp file, SCIPMILPSolver writes a
   * .cip file for a problem with quadratic terms, MOSEKMILPSolver always
   * writes the LP format. */
  strOutputFile ,
  /// accepted and of no effect
  /**< The value is kept [see get_str_par()] and never read: no :MILPSolver
   * reads a warm start from a file. A starting point of a MIP can be given
   * by add_mip_starts(). The default is "". */
  strWarmStartSolution ,
  /// accepted and of no effect, as strWarmStartSolution
  strWarmStartVariables ,
  strLastAlgParMILP  ///< 1st allowed new string parameter for derived classes
  };

 /// enum for vector-of-int parameters
 enum vint_par_type_MILP {
  ///< first allowed new vector-of-int parameter for derived classes
  vintLastAlgParMILP = vintLastParCDAS
  };

 /// enum for vector-of-double parameters
 enum vdbl_par_type_MILP {
  /// first allowed new vector-of-double parameter for derived classes
  vdblLastAlgParMILP = vdblLastParCDAS
  };

 /// enum for vector-of-string parameters
 enum vstr_par_type_MILP {
  /// first allowed new vector-of-string parameter for derived classes
  /// (MILPSolver itself defines none: the path-based sub-Block ignore
  /// list previously here as vstrMILPIgnSBlks has been promoted to the
  /// Solver base interface via Solver::set_excluded_blocks(), which
  /// takes a typed std::unordered_set<Block*> instead of slash-separated
  /// paths; see Solver.h)
  vstrLastAlgParMILP = vstrLastParCDAS
  };

 using Index = Block::Index;  // "import" Index from Block

 using v_off_diag_term = QuadFunction::v_off_diag_term;
                              // "import" v_off_diag_term from QuadFunction
 using Qmat = QuadFunction::Qmat; // "import" Qmat from QuadFunction
 using Coefficient = QuadFunction::Coefficient;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and destructor
 * @{ */

 MILPSolver( void ) : CDASolver() , throw_reduced_cost_exception( 0 ) {
  v_events.resize( e_last_event_type_MILPS );
  }

/*--------------------------------------------------------------------------*/

 ~MILPSolver() override {
  for( auto & i : colname )
   delete[] i;
  for( auto & i : rowname )
   delete[] i;
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- PUBLIC METHODS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Clear and load the problem
  *
  * The following two methods include the main logic of the class. They are
  * called in the set_Block() method to build the problem when the MILPSolver
  * is [re]registered to a Block, but also when a NBModification is processed.
  * Note: A derived class can override these methods but must call the base
  * versions if it wants to use the matrix-based representation (which is
  * the only rationale for deriving from MILPSolver in the first place).
  *
  * Note that it is generally assumed that the "sparse matrix as a vector of
  * doubles + two vectors of int, plus vectors for costs, bounds and lhs/rhs
  * of constraints" representation of the MILP problem is only useful when
  * initialising the actual MILP solver in derived classes, and can be
  * deleted right after that: any change in the formulation should directly
  * happen in the solver internal representation. However, MILPSolver still
  * has a role at least in keeping updated the dictionaries that map the
  * [Col]Variable and [FRow]Constraint of the Block into the columns and
  * rows of the coefficient matrix and back. Furthermore, MILPSolver is also
  * engineered to be able to be used in isolation (that is, it is not an
  * abstract class) for just keeping up the standard matrix-based
  * representation of the MILP. For this reason, it is possible to freely
  * choose which parts of the matrix-based representation will be discarded
  * after that the problem has been loaded in the underlying solver (if any)
  * and which ones will rather be kept, and properly updated. This is
  * controlled by the parameter of the clear_problem() method.
  *
  * IMPORTANT NOTE: retaining the information related to the Objective, the
  *                 LHS/RHS of the Constraint and the LB/UB of the Variable
  *                 and changing it when Modification are received is
  *                 properly implemented, but doing the same for the matrix
  *                 is currently *not*. Hence, exceptions will be thrown if
  *                 the matrix is kept and a Modification changing it occurs.
  * @{ */

 /// clears the description of the MILP
 /** Clears the matrix-based representation of the MILP.
  *
  * The input parameter is a bitwise value that allows to specify which
  * vectors should be cleared. From the LSB to the MSB:
  *
  * - 1 clears the constraint matrix, xctype the column/row names
  * - 2 clears the OF related vectors (objective and q_objective)
  * - 4 clears rhs, rngval and sense
  * - 8 clears lb and ub
  * - 16 keeps the memory of the cleared vectors, which are otherwise
  *   given back.
  *
  * To clear everything, use what = 15.
  *
  * Note: this method is provided so the user can clear the stuff that
  * she is sure IT WILL NOT BE CHANGED. If some vectors are cleared and
  * a method tries to change them, it will throw exception! */

 virtual void clear_problem( unsigned int what );

/*--------------------------------------------------------------------------*/
 /// loads the problem from the Block into the MILP vectors

 virtual void load_problem( void );

/*--------------------------------------------------------------------------*/
 /// scans a static group of FRowConstraint or ColVariable
 /** This function is called from load_problem() for each group of static
 * FRowConstraint or ColVariable of a Block, whatever the shape of the group:
 * the elements are visited in storage order and each run of contiguous ones
 * is recorded, so that the index of an element can be found back from its
 * address. A group of any other type, e.g., of :OneVarConstraint, is left
 * alone.
 *
 * @param group     The group being scanned.
 * @param qb        The block from which the group originated.
 * @param num_block Sequential number of the block in MILPSolver.
 * @param set       Index of the group within qb.
 * @param counter   Current number of elements of type T that have been
 *                  scanned.
 * @tparam T        The element type of the group. Should be either
 *                  FRowConstraint or ColVariable, depending on the group
 *                  being scanned.
 */

 template< typename T >
 void scan_group( const BaseGroup & group , Block * qb , Index num_block ,
                  Index set , Index & counter );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// scans a dynamic group of FRowConstraint or ColVariable
 /** The dynamic counterpart of scan_group(): the elements of a dynamic group
  * come and go one by one, so each of them gets its own entry of the
  * dictionaries. */

 template< typename T >
 void scan_dynamic_group( const BaseGroup & group , Block * qb ,
                          Index num_block , Index set , Index & counter );

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Getters for the vectors of the MILP problem.
 *
 * The following methods return the data that define the MILP problem.
 * @{ */

 /// returns the number of variables/columns
 [[nodiscard]] int get_numcols( void ) const { return( numcols ); }

 /// returns the number of constraints/rows
 [[nodiscard]] int get_numrows( void ) const { return( numrows ); }

 /// returns the number of columns reserved at the load
 /** These are among the get_numcols() ones, and have no ColVariable; they
  * are those of all the classes of the hierarchy [see reserved_slots()]. */
 [[nodiscard]] int get_num_reserved_cols( void ) const {
  return( f_rsv_cols );
  }

 /// returns the number of rows reserved at the load
 /** These are among the get_numrows() ones, and have no FRowConstraint;
  * they are those of all the classes of the hierarchy [see
  * reserved_slots()]. */
 [[nodiscard]] int get_num_reserved_rows( void ) const {
  return( f_rsv_rows );
  }

 /// returns the number of fake dynamic columns of the back-end
 /** These are among the get_numcols() ones, and have no ColVariable
  * [see add_fake_cols()]. */
 [[nodiscard]] int get_num_fake_cols( void ) const {
  return( f_fake_cols );
  }

 /// returns the number of fake dynamic rows of the back-end
 /** These are among the get_numrows() ones, and have no FRowConstraint
  * [see add_fake_rows()]. */
 [[nodiscard]] int get_num_fake_rows( void ) const {
  return( f_fake_rows );
  }

  /// returns the number of quadratic constraints/rows
 [[nodiscard]] int get_numquadrows( void ) const { return( numquadrows ); }

 /// returns the number of non-zero elements
 [[nodiscard]] int get_nzelements( void ) const { return( matval.size() ); }

 /// returns the sense of the objective function, see CPXchgobjsen()
 [[nodiscard]] int get_objsense( void ) const { return( objsense ); }

 /// returns the linear coefficients of the objective function
 [[nodiscard]] const std::vector< double > & get_objective( void ) const {
  return( objective );
  }

 /// returns the quadratic coefficients of the objective function
 [[nodiscard]] const std::vector< double > & get_q_objective( void ) const {
  return( q_objective );
  }

 /// returns the RHS values of the constraints
 [[nodiscard]] const std::vector< double > & get_rhs( void ) const {
  return( rhs );
  }

 /// returns the range values of the ranged constraints
 [[nodiscard]] const std::vector< double > & get_rngval( void ) const {
  return( rngval );
  }

 /// returns the sense of the constraints, see  CPXchgsense()
 [[nodiscard]] const std::vector< char > & get_sense( void ) const {
  return( sense );
  }

 /// returns matbeg, one of the arrays that define the constraint matrix
 [[nodiscard]] const std::vector< int > & get_matbeg( void ) const {
  return( matbeg );
  }

 /// returns matcnt, one of the arrays that define the constraint matrix
 [[nodiscard]] const std::vector< int > & get_matcnt( void ) const {
  return( matcnt );
  }

 /// returns matind, one of the arrays that define the constraint matrix
 [[nodiscard]] const std::vector< int > & get_matind( void ) const {
  return( matind );
  }

 /// returns matval, one of the arrays that define the constraint matrix
 [[nodiscard]] const std::vector< double > & get_matval( void ) const {
  return( matval );
  }

 /// returns the lower bounds on the variables
 [[nodiscard]] const std::vector< double > & get_var_lb( void ) const {
  return( lb );
  }

 /// returns the upper bounds on the variables
 [[nodiscard]] const std::vector< double > & get_var_ub( void ) const {
  return( ub );
  }

 /// returns the types of the variables
 [[nodiscard]] const std::vector< char > & get_xctype( void ) const {
  return( xctype );
  }

 /// returns the names of the constraints/rows
 [[nodiscard]] const std::vector< char * > & get_rowname( void ) const {
  return( rowname );
  }

 /// returns the names of the variables/columns
 [[nodiscard]] const std::vector< char * > & get_colname( void ) const {
  return( colname );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Informative methods about different aspect of the problem
 *
 * The following methods are used to provide useful information about the
 * internal status of the problem (e.g. number of nodes explored ).
 * These methods are not properly implemented in the base class MILPSolver
 * as they should be overwritten in derived classes.
 * @{ */

 /// Returns the number of nodes explored so far.
 [[nodiscard]] virtual int get_explored_nodes( void ) const {
  throw( std::runtime_error( "Function get_explored_nodes is not supported "
    "by the current *MILPSolver" ) );

  return( 0 );
  }

 /// Returns the estimated number of nodes to explore.
 [[nodiscard]] virtual long get_left_nodes( void ) const {
  throw( std::runtime_error( "Function get_left_nodes is not supported "
    "by the current *MILPSolver" ) );

  return( 0 );
  }

 /// Returns a true value if a feasible solution is known,
 //  false otherwise.
 [[nodiscard]] virtual bool has_feasible_sol( void ) {
  throw( std::runtime_error( "Function has_feasible_sol is not supported "
    "by the current *MILPSolver" ) );

  return( 0 );
  }

 /// Returns elapsed solver runtime (in second).
 [[nodiscard]] virtual double get_runtime( void ) const {
  throw( std::runtime_error( "Function get_runtime is not supported "
    "by the current *MILPSolver" ) );

  return( 0 );
  }

 /// Returns a unique identifier for the node currently being explored
 //  in the branch-and-bound algorithm for a MIP problem.
 //
 /// NOTE: This method should only be called during the callback process
 //  and in specific situations (e.g., when a new incumbent solution is
 //  found, and you need to identify the node from which it originates).
 [[nodiscard]] virtual long get_id_node( void ) const {
  throw( std::runtime_error( "Function get_id_node is not supported "
    "by the current *MILPSolver" ) );

  return( 0 );
  }

 /// gives the back-end starting solutions of a MIP
 /** Each start k is given by varidxs[ k ], the indices of the columns of
  * the problem in the order of index_of_variable(), and varvalues[ k ],
  * their values; a start may give only some of the columns, the back-end
  * completing it if it can. The starts are given to the back-end at once,
  * and they act on its next MIP solve. CPXMILPSolver, GRBMILPSolver and
  * SCIPMILPSolver implement it, HiGHSMILPSolver and MOSEKMILPSolver with
  * the first start only, the others throw std::runtime_error. */
 virtual void add_mip_starts(
  std::vector< std::vector< int > > varidxs ,
  std::vector< std::vector< double > > varvalues ) {

    throw( std::runtime_error( "Function add_mip_starts is not supported "
      "by the current *MILPSolver" ) );

    return;
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods that use the dictionaries
  *
  * The following methods use the dictionaries to get the indices of the
  * Variables/Constraints from the pointers and viceversa.
  *
  * We provide separate methods for looking into static, dynamic or both parts
  * of the problem, so we can reduce searching time when possible.
  * @{ */

 /// returns the matrix column index of a given variable
 /** Returns the matrix column index of a given variable.
  *
  * @param var a pointer to a ColVariable
  * @return the corresponding matrix column index, or Inf< int >() if the
  *         ColVariable was not found */

 int index_of_variable( const ColVariable * var ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// where index_of_variable( var , hint ) looks first
 struct ColumnHint {
  /// the run of static columns of the last static one found, by its
  /// position in idx_to_svar
  std::size_t run = std::numeric_limits< std::size_t >::max();
  int col = -1;  ///< the last dynamic column found
  };

 /// index_of_variable(), looking first next to the column found last
 /** As index_of_variable(), but the run of static columns of the last static
  * column found and the next one, then the dynamic column after the last
  * dynamic one found and that one, are tried first, \p hint being updated
  * with what is found. The Variable of a row of most problems go along
  * the columns, and those are then found in O(1) each, rather than by two
  * binary searches.
  *
  * @param var a pointer to a ColVariable
  * @param hint what the last call with \p hint has found
  * @return the corresponding matrix column index, or Inf< int >() if the
  *         ColVariable was not found */

 int index_of_variable( const ColVariable * var , ColumnHint & hint ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the matrix column index of a given static variable
 /** Returns the matrix column index of a given static variable.
  *
  * @param var a pointer to a ColVariable
  * @return the corresponding matrix column index, or Inf< int >() if the
  *         ColVariable was not found among the static ones */

 int index_of_static_variable( const ColVariable * var ) const;

 /// the position in svar_to_idx of the run of \p var, or the largest
 /// std::size_t if \p var is not a static column
 std::size_t static_run( const ColVariable * var ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /** Returns the matrix column index of a given dynamic variable.
  *
  * @param var a pointer to a ColVariable
  * @return the corresponding matrix column index, or Inf< int >() if the
  *         ColVariable was not found among the dynamic ones */

 int index_of_dynamic_variable( const ColVariable * var ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the matrix row index of the given constraint
 /** Returns the matrix row index of the given constraint.
  *
  * @param con a pointer to a FRowConstraint
  * @return the corresponding matrix row index, or Inf< int >() if the
  *         FRowConstraint was not found */

 int index_of_constraint( const FRowConstraint * con ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the matrix row index of the given static constraint
 /** Returns the matrix row index of the given static constraint.
  *
  * @param con a pointer to a FRowConstraint
  * @return the corresponding matrix row index, or Inf< int >() if the
  *         FRowConstraint was not found among the static ones */

 int index_of_static_constraint( const FRowConstraint * con ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the matrix row index of the given dynamic constraint
 /** Returns the matrix row index of the given dynamic constraint.
  *
  * @param con a pointer to a FRowConstraint
  * @return the corresponding matrix row index, or Inf< int >() if the
  *         FRowConstraint was not found among the dynamic ones */

 int index_of_dynamic_constraint( const FRowConstraint * con ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the variable corresponding to the given column index
 /** Returns the variable corresponding to a variable matrix column index.
  *
  * @param i a constraint matrix column index
  * @return a pointer to the corresponding ColVariable, or nullptr if \p i
  *         is an invalid variable index or a column of the back-end
  *         [see is_backend_col()] */

 const ColVariable * variable_with_index( int i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the static variable corresponding to the given column index
 /** Returns the static variable corresponding to the given variable
  * matrix column index.
  *
  * @param i a constraint matrix column index
  * @return a pointer to the corresponding ColVariable, or nullptr if \p i
  *         is an invalid static variable index */

 const ColVariable * static_variable_with_index( int i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the dynamic variable corresponding to the given column index
 /** Returns the dynamic variable corresponding to the given variable
  * matrix column index.
  *
  * @param i a constraint matrix column index
  * @return a pointer to the corresponding ColVariable, or nullptr if \p i
  *         is an invalid dynamic variable index */

 const ColVariable * dynamic_variable_with_index( int i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the constraint corresponding to the given matrix row index
 /** Returns the constraint corresponding to the given matrix row index.
  *
  * @param i a constraint matrix row index
  * @return a pointer to the corresponding FRowConstraint, or nullptr if \p i
  *         is an invalid constraint index or a row of the back-end
  *         [see is_backend_row()] */

 const FRowConstraint * constraint_with_index( int i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the static constraint corresponding to the given row index
 /** Returns the static constraint corresponding to the given constraint
  * matrix row index.
  *
  * @param i a constraint matrix row index
  * @return a pointer to the corresponding FRowConstraint, or nullptr if \p i
  *         is an invalid static constraint index */

 const FRowConstraint * static_constraint_with_index( int i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the dynamic constraint corresponding to the given row index
 /** Returns the dynamic constraint corresponding to the given constraint
  * matrix row index.
  *
  * @param i a constraint matrix row index
  * @return a pointer to the corresponding FRowConstraint, or nullptr if \p i
  *         is an invalid dynamic constraint index */

 const FRowConstraint * dynamic_constraint_with_index( int i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of a column in the problem the back-end read before
 /** Each load_problem() but the first one finds, for each column of the
  * problem it loads, the one of the same ColVariable in the problem loaded
  * before it, so that a back-end that loads the problem again whole at a
  * Modification [see reload_on_modification()] can start its solve from
  * the previous one even if columns have been added or removed. The
  * ColVariable are told apart by their address, hence a Variable created
  * where a deleted one was is taken for it: what is carried over is only
  * the start of a solve, which this cannot make wrong.
  *
  * For a back-end that changes the structure in place [see
  * updates_structure_in_place()], the problem before is the one it has
  * last read, i.e., that of its last consumed_changes(): from then on each
  * column added gets -1 and each removal moves the others down, and a
  * load_problem() in between maps to that problem as well.
  *
  * @param j a column index of the problem of now
  * @return its index in the problem before, or -1 if it was not there (or
  *         there was no such problem) */

 [[nodiscard]] int previous_column_index( int j ) const {
  return( ( j >= 0 ) && ( std::size_t( j ) < v_prev_col.size() ) ?
          v_prev_col[ j ] : -1 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of a row in the problem the back-end read before
 /** The same as previous_column_index() for the rows, told apart by the
  * address of their FRowConstraint.
  *
  * @param i a row index of the problem of now
  * @return its index in the problem before, or -1 if it was not there (or
  *         there was no such problem) */

 [[nodiscard]] int previous_row_index( int i ) const {
  return( ( i >= 0 ) && ( std::size_t( i ) < v_prev_row.size() ) ?
          v_prev_row[ i ] : -1 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the number of columns and rows of the problem the back-end read before
 /** The sizes of the problem the indices of previous_column_index() and
  * previous_row_index() refer to, 0 and 0 if there was none. */

 [[nodiscard]] std::pair< int , int > previous_sizes( void ) const {
  return( std::make_pair( prev_numcols , prev_numrows ) );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 /// Writes the LP on the specified file
 virtual void write_lp( const std::string & filename ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// Returns the number of nodes used to solve a MIP
 [[nodiscard]] virtual int get_nodes( void ) const { return( 0 ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// Returns the number of integer variables
 [[nodiscard]] int get_num_integer_vars( void ) const { return( int_vars ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

/**
 * Adds a new warm start to the solver. See Solver.h for further details.
 *
 * NOTE: Partial solutions are allowed. In such cases, the solver will attempt
 * to infer values for the unspecified variables.  */
 //void add_warm_start( const Solution * sol ,
  //                    const std::vector< AbstractPath > varpaths ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

/**
 * Adds a set of warm start to the solver. See Solver.h for further details.
 *
 * NOTE: Partial solutions are allowed. In such cases, the solver will attempt
 * to infer values for the unspecified variables.  */
//void add_warm_start( const std::vector< Solution * > sols ,
//                     const std::vector< AbstractPath > varpaths ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 #ifdef MILPSolver_DEBUG
  /// Check the dictionaries for inconsistencies
  virtual void check_status( void );
 #endif

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Methods derived from base classes
 *  @{ */

 /// sets the Block that the Solver has to solve and build the MILP vectors
 void set_Block( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the kinds of Modification the MILPSolver reads: the abstract ones
 /** The MILPSolver works on the abstract representation of the Block, and
  * therefore it reads all the abstract kinds [see Solver::concerned_by()],
  * the integrality of the Variable included (which is kept even when it is
  * relaxed, since intRelaxIntVars may change): the physical Modification,
  * which it has no use for, do not reach it. */

 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  return( Modification::eModAbst );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// compute() entry point shared by all the *MILPSolver derived classes
 /** The base compute() takes care of:
  *
  * - acquiring the appropriate locks (Solver mutex; on the Block, write
  *   lock() if cut separation may happen during the solve, otherwise
  *   read_lock() only for the duration of process_modifications());
  *
  * - dispatching pending Modification (via process_modifications());
  *
  * - dispatching to the derived class via guts_of_compute() to perform
  *   the actual back-end solve;
  *
  * - if intRelaxIntVars == 2, wrapping guts_of_compute() in an LP
  *   cut-separation loop: after each solve the LP solution is written
  *   into the Block Variable (via get_var_solution()),
  *   generate_dynamic_constraints() is called on the Block, and the
  *   resulting new Modification (if any) is processed before the next
  *   guts_of_compute() iteration, also after a solve that returned
  *   kLowPrecision. The loop terminates when no new Modification is
  *   produced or intMaxCutPasses rounds have been done.
  *
  * A MIP solve that the callback of a derived class interrupts because
  * the incumbent or the bound of the search has reached dblUpCutOff or
  * dblLwCutOff [see Solver.h] returns kCutOff, which is in [ kOK , kError )
  * as kStopTime is, rather than the error status of an interrupted run.
  * Nothing is then proved optimal: as after kStopTime, get_lb() and get_ub()
  * give the value of the incumbent, if any, on its side and the bound of the
  * search on the other, either of them infinite if the solve has none, and
  * get_var_solution() gives the incumbent. The cutoffs are not checked on
  * a continuous problem, nor with intRelaxIntVars == 2.
  *
  * A continuous problem (no integer Variable, or intRelaxIntVars != 0) that
  * guts_of_compute() solves with no proof of optimality (kLowPrecision)
  * gives kOK if the gap that the back-end measures on its solution [see
  * low_precision_gap()] is within dblRelAcc or dblAbsAcc [see
  * within_accuracy()]; otherwise the back-end may solve it once more in
  * some other way [see low_precision_retry()], after which the gap is
  * looked at again, and kLowPrecision is returned only if it is still
  * beyond the accuracy [see get_num_low_precision_retries()].
  *
  * The estimate of the optimal value given by set_value_estimate() serves
  * this compute() only. For a MIP (not with intRelaxIntVars == 2), its end
  * that the optimum is not worse than (the upper one when minimizing, the
  * lower one when maximizing), made weaker by the accuracy of the Solver
  * (the largest of 1e-6, dblRelAcc, both relative to max{ 1 , |v| }, and
  * dblAbsAcc, if finite), is given to the back-end as a limit on the value
  * of the solutions it looks for [see set_objective_limit()]. If the solve
  * then ends kInfeasible, kCutOff, kUnbounded (an "infeasible or unbounded"
  * of the presolve, which the limit may cause, while it cuts no ray) or kOK
  * with no solution or with one worse than the limit, and not because of
  * dblUpCutOff or dblLwCutOff, the estimate was wrong (or right but for
  * the accuracy) and the problem is solved again without the limit, so
  * that the answer is that of a solve without the estimate [see
  * get_num_estimate_limits() and get_num_estimate_retries()]. The other
  * end is neither read nor kept [see set_value_estimate()].
  *
  * dblMaxTime is the limit of the whole compute(), not of each solve of the
  * back-end in it: the load of the problem, the Modification, the solve
  * again without the estimate, the passes of the cut separation and every
  * solve that a derived class runs within one guts_of_compute() (a solve
  * from scratch after numerical troubles, the barrier after the simplex,
  * ...) are counted in it, each solve being
  * given what is left of it [see time_left()]. A derived class whose
  * compute() calls this one several times (as MILPRelaxationSolver with
  * its feasibility pump) keeps the start of the first call for the others
  * [see f_keep_start], so that dblMaxTime bounds the whole of its
  * compute().
  *
  * If the Block cannot be locked (or read_lock()-ed, when the solve does
  * not write in it), compute() returns kBlockLocked without solving, as
  * Solver::compute() prescribes, and no solution is available until the
  * next compute().
  *
  * A guts_of_compute() that throws std::system_error (say, the back-end
  * could not create its threads, the process or its user being at its limit
  * of threads or of address space) makes compute() return kError, with the
  * reason on std::cerr, the locks given back. A failure of this kind in a
  * thread of the back-end other than the calling one (as when a worker of
  * the TBB that MOSEK uses cannot create another worker) cannot be caught
  * here, and std::terminate() ends the process: a back-end whose threads
  * may fail so checks them before it starts them [see
  * can_create_threads()].
  *
  * Derived classes should *not* override compute(); they should instead
  * override guts_of_compute(). */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
 /// keeps the end of the estimate that the optimum is not worse than
 /** Keeps, of the estimate [ \p lo , \p up ] of the optimal value for the
  * next compute() [see ThinComputeInterface::set_value_estimate()], only
  * the end that the optimum is not worse than in the sense that the problem
  * has when it is given, \p up when minimizing and \p lo when maximizing,
  * which replaces the one given before, if any; the other end is neither
  * read nor kept. The next compute() uses it and forgets it [see
  * compute()]; a sense changed in between makes it a wrong estimate, which
  * compute() detects as any other. */

 void set_value_estimate( double lo = - Inf< double >() ,
			  double up = Inf< double >() ) override {
  f_est_end = ( objsense == -1 ) ? lo : up;
  }

/*--------------------------------------------------------------------------*/
 /// does nothing as there is nothing to do
 void get_var_solution( Configuration * solc ) override {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// takes a get_numcols()-vector of doubles and writes it as var solution
 /** The get_numcols()-vector \p x is supposed to encode a var solution in the
  * natural format, i.e., x[ i ] is the value of the ColVariable corresponding
  * to the i-th column in the coefficient matrix as constructed by
  * MILPSolver; this method writes it in the Block. It can obviously be used
  * to implement get_var_solution().
  *
  * \p solc selects the part of the solution that is written, as the
  * Configuration of get_var_solution() [see Solver.h] does. If it is a
  * SimpleConfiguration< std::vector< int > >, only the ColVariable of the
  * Block that its f_value lists are written: an index k >= 0 stands for the
  * k-th sub-Block of the Block, i.e., get_nested_Block( k ), together with
  * all its sub-Blocks, recursively, while -1 stands for the ColVariable of
  * the Block itself, without those of its sub-Blocks. If it is a
  * SimpleConfiguration< std::map< std::string , Configuration * > >, the
  * "meta" format of Solver::get_var_solution(), the Blocks it chooses by
  * classname() are written as the Configuration they are mapped to says,
  * which is read for that Block in the same way: positional, "meta" in its
  * turn, or nullptr for all of it. Any other Configuration, nullptr
  * included, asks for the whole solution. An index that is neither -1 nor
  * that of a sub-Block throws std::invalid_argument.
  * The columns not asked for are skipped a group at a time, so writing a
  * part costs in proportion to the part rather than to the whole Block.
  * A fixed ColVariable keeps its value: the one the back-end gives, off
  * it by the tolerance of the back-end, is not written. */

 void write_var_solution( const std::vector< double > & x ,
                          Configuration * solc = nullptr );

/*--------------------------------------------------------------------------*/
 /// does nothing as there is nothing to do
 void get_dual_solution( Configuration * solc ) override {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// takes two vectors of doubles and writes them as dual solution
 /** The get_numrows()-vector \p pi and the get_numcols()-vector \p rc are
  * supposed to encode dual a solution in the natural format, i.e., pi[ j ]
  * is the value of the dual variable of to the FRowConstraint corresponding
  * to the j-th row in the coefficient matrix as constructed by
  * MILPSolver, while rc[ i ] is the value of the reduced cost of the
  * ColVariable corresponding to the i-th column in the coefficient matrix
  * as constructed by MILPSolver; this method writes them in the Block if
  * they are provided, i.e., both pi and rc may be empty(), in which case
  * they are ignored.
  *
  * Note that the reduced cost part is nontrivial, in that there is not
  * really such a thing as the reduced cost of a ColVariable; it is written
  * as the dual variable of the OneVarConstraint on that ColVariable, and
  * only one of them gets it, all the others being given 0. For a ColVariable
  * that is not fixed, the bound of each side is the tightest
  * OneVarConstraint on it, and the sign of rc[ i ] chooses the side: in a
  * minimization, if \f$ rc_i \geq 0 \f$ the reduced cost goes to the
  * lower bound, if \f$ rc_i \leq 0 \f$ (and the lower bound has not got
  * it) to the upper one, in both cases as the dual \f$ - rc_i \f$, as for
  * the rows; in a maximization, whose reduced cost at a lower bound is
  * \f$ \leq 0 \f$, the two signs are swapped, the dual still being
  * \f$ - rc_i \f$, which is the sign convention of RowConstraint for a
  * maximization [see RowConstraint]. So a two-sided OneVarConstraint,
  * which is the bound of both sides, takes it whatever its sign, and of two
  * one-sided ones the reduced cost goes to the one the sign points to. For
  * a fixed ColVariable it goes to the OneVarConstraint whose two sides are
  * both equal to its value. A reduced cost of the sign of a side that has no OneVarConstraint is lost
  * if its absolute value is at most 1e-6 (the sign noise of the solutions of
  * an interior-point method), and makes the method throw std::logic_error
  * otherwise; a ColVariable with no OneVarConstraint at all loses it, unless
  * intThrowReducedCostException asks to throw when it has a finite nonzero
  * bound.
  *
  * This method can obviously be used to implement get_dual_solution().
  *
  * \p solc selects the part of the solution that is written as in
  * write_var_solution(): the dual values of the FRowConstraint and the
  * reduced costs of the ColVariable of the Block it lists, a row or column
  * belonging to the Block its Constraint or Variable belongs to.
  *
  * If \p direction is true, \p pi and \p rc are an unbounded dual
  * direction (a certificate of infeasibility), which is the same whatever
  * the sense of the objective and which the derived classes give as for a
  * minimization: in a maximization both are then taken with the opposite
  * sign, so that the direction written in the Block is in the convention
  * of a maximization, as a dual solution is [see RowConstraint], and each
  * reduced cost goes to the same bound as in a minimization. */

 void write_dual_solution( const std::vector< double > & pi ,
			   const std::vector< double > & rc ,
			   Configuration * solc = nullptr ,
			   bool direction = false );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// true if the solver handed over the value of the dual direction
 /** The value is the one the solver computes while producing the certificate,
  * and it is only there if the solver both computes it and gives it out: the
  * derived classes that do record it during get_dual_direction() [see
  * f_dual_direction_value]. */

 [[nodiscard]] bool has_dual_direction_value( void ) override {
  return( ! std::isnan( f_dual_direction_value ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the value of the dual direction produced by the last get_dual_direction()
 /** What the back-end reports for its own certificate, which is CPLEX's
  * dualfarkas proof and Gurobi's FarkasProof; MOSEK, Clarabel, PIQP and
  * OSQP compute it out of the certificate, as the sum of the finite sides
  * of the rows and bounds times their multipliers, and the other back-ends
  * do not have it [see has_dual_direction_value()].
  *
  * THIS IS NOT THE CONSTANT OF THE CUT THE CERTIFICATE GIVES, and the two are
  * different numbers on any but the smallest models. What gives that constant
  * is walking the Block and accumulating \f$ - \pi_i b_i \f$ over rows and
  * bounds, each taken on the side its multiplier points to (the multipliers
  * reach the Constraint negated, see write_dual_solution()), and that is what
  * a consumer has to do. On the small infeasible instance of the MILPSolver
  * test the two happen to agree, CPLEX and Gurobi reporting 0.6 against
  * multipliers summing to -0.6; on a real one they do not, measured 106000
  * against a certificate worth 6000, the difference being nine of the twelve
  * columns the certificate uses aggregated on the opposite bound. */

 [[nodiscard]] OFValue get_dual_direction_value( void ) override {
  return( f_dual_direction_value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the iterations of the back-end in the last compute()
 /** The iterations that the back-end has made in the last compute(), all
  * its solves summed [see elapsed_iter], what an iteration is being the
  * back-end's own (e.g., a change of the working set for an active-set
  * method, the simplex and interior point iterations of an LP solver, those
  * of the LP relaxations of a MIP); 0 for a back-end that does not count
  * them. */

 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( elapsed_iter );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the compute() answered without running the back-end
 /** The number of compute(), since the Solver was constructed, that the
  * optimal basis of the last solve has answered [see intCertifyBasis]:
  * those that returned kOK with the certified solution and those that
  * returned kCutOff with the bound of its dual solution. */

 [[nodiscard]] long get_num_certified( void ) const {
  return( f_num_certified );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the compute() whose back-end had the limit of the estimate
 /** The number of compute(), since the Solver was constructed, whose solve
  * the back-end has made with the limit on the value of the solutions that
  * comes from the estimate of set_value_estimate() [see compute()]. */

 [[nodiscard]] long get_num_estimate_limits( void ) const {
  return( f_num_est_limits );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the compute() that solved again without the limit of the estimate
 /** The number of compute(), among those of get_num_estimate_limits(),
  * whose solve with the limit has found no solution, and that have then
  * solved the problem again without it [see compute()]. */

 [[nodiscard]] long get_num_estimate_retries( void ) const {
  return( f_num_est_retries );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the compute() that solved a continuous problem once more
 /** The number of compute(), since the Solver was constructed, whose
  * continuous problem the back-end has solved once more after an answer
  * with no proof of optimality and a gap beyond the accuracy [see
  * compute() and low_precision_retry()]. */

 [[nodiscard]] long get_num_low_precision_retries( void ) const {
  return( f_num_low_precision_retries );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the compute() that ran the back-end
 /** The number of compute(), since the Solver was constructed, that have
  * given the problem to the back-end, i.e., all those that the optimal
  * basis of the last solve has not answered [see get_num_certified()]. */

 [[nodiscard]] long get_num_solved( void ) const {
  return( f_num_solved );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the phases in which the time of the Solver is split
 /** The phases of get_phase_time(), which tell the time spent in the
  * library of the back-end (ePhaseSetup and ePhaseSolve) from the time
  * spent by MILPSolver and by the derived class to give the problem to it
  * and to take its solution back. */

 enum phase_type {
  ePhaseCompute = 0 ,  ///< all of compute()
  ePhaseModel ,        ///< loading the problem, processing the Modification
                       /**< load_problem(), in set_Block() and in
   * compute(), and the processing of the Modification in compute(); for a
   * back-end whose model is changed in place (e.g., GRBMILPSolver) it
   * includes the calls of its library that change the model. */
  ePhaseGuts ,         ///< guts_of_compute() and certify_bounds()
                       /**< All of them, ePhaseSetup and ePhaseSolve
   * included, and what the derived class does before and after them: for
   * a back-end that takes the problem as arrays of its own (e.g.,
   * DAQPMILPSolver), building them. */
  ePhaseSetup ,        ///< the library of the back-end setting it up
                       /**< The calls of the library that set up its data
   * and factorize them before a solve, when they are distinct from it (e.g.,
   * osqp_setup(), setup_daqp() and daqp_update_ldp()), within ePhaseGuts;
   * 0 for a back-end that does it within the solve (e.g., GRBoptimize()). */
  ePhaseSolve ,        ///< the library of the back-end solving
                       /**< The calls of the library that solve (e.g.,
   * GRBoptimize() and daqp_solve()), within ePhaseGuts, with what the
   * callbacks of the back-end do while it runs; for FASTQPAMILPSolver, whose
   * algorithm is not in a library, all of guts_of_compute(). */
  ePhaseSolution ,     ///< get_var_solution() and get_dual_solution()
  e_last_phase         ///< the number of phases
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the wall-clock seconds spent in a phase [see phase_type]
 /** The seconds spent in the phase since the Solver was constructed, or
  * since the last call of reset_phase_times(), out of one reading of
  * std::chrono::steady_clock at each end of the phase; a phase within
  * another one of the same kind (e.g., load_problem() called by compute())
  * is not counted twice. The time of the interface between the Block and
  * the back-end is then that of ePhaseCompute and of ePhaseSolution less
  * that of ePhaseSetup and of ePhaseSolve, plus that of the load_problem()
  * of set_Block(), which is in ePhaseModel only. */

 [[nodiscard]] double get_phase_time( phase_type phase ) const {
  return( f_phase_time[ phase ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets to 0 the seconds of all the phases [see get_phase_time()]

 void reset_phase_times( void ) { f_phase_time.fill( 0 ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the events of MILPSolver, on top of those of ThinComputeInterface

 enum event_type_MILPS {
  eProgress = e_last_event_type ,  ///< the incumbent or the bound moves
                                   /**< Called, by the back-ends that can,
   * each time the incumbent or the bound of a MIP search changes, while it
   * runs, get_progress() telling them; the handler runs within a callback
   * of the back-end, possibly from one of its threads but never two at a
   * time, and what it returns is not read. HiGHSMILPSolver and
   * SCIPMILPSolver call it; when no handler is set, nothing is done. */
  e_last_event_type_MILPS          ///< first new event of derived classes
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the events supported: those of ThinComputeInterface and eProgress

 [[nodiscard]] EventID max_event_number( void ) const override {
  return( e_last_event_type_MILPS );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the state of a MIP search, as given to the handlers of eProgress

 struct Progress {
  double incumbent;  ///< the value of the incumbent, +-INF if none
  double bound;      ///< the bound on the optimal value, +-INF if none
  long nodes;        ///< the nodes of the search so far, -1 if not known
  double time;       ///< the seconds since the start of compute()
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the state being given to the handlers of eProgress
 /** The values are in the sense of the problem and with the constant of
  * the objective, as get_lb() and get_ub() give them. */

 [[nodiscard]] const Progress & get_progress( void ) const {
  return( f_progress );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the residuals of the last check of the optimality conditions
 /** The primal residual, the dual residual and the gap of the solution
 * returned by the last compute() [see dblKKTTol], NaN for those that were
 * not measured, all of them if the check is off or the solve did not
 * return kOK. */

 [[nodiscard]] const std::array< double , 3 > & get_kkt_residuals( void )
  const { return( kkt_residuals ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the safe bound of the last compute() [see intSafeBound]
 /** A lower bound on the optimal value of a minimization (an upper one of a
  * maximization) computed out of the solution and the duals of the last
  * compute() as intSafeBound says, - infinity (+ infinity) if a multiplier
  * of a bound points to an infinite one, NaN if it was not computed
  * (intSafeBound is 0, the solve did not return kOK, or the problem is not
  * one for which it is computed). */

 [[nodiscard]] double get_safe_bound( void ) const { return( f_safe_bound ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// whether the back-end takes the ConeConstraint \p c
 /** A ConeConstraint [see ConeConstraint.h] is not a row of the matrix:
  * a back-end that takes it loads F x + g in K as a conic constraint of its
  * own, and this method tells whether it takes \p c, in its kind and in its
  * dimension. The base class takes none, and load_problem() and the
  * addition of a ConeConstraint to a loaded problem throw
  * std::invalid_argument, before changing anything, on a ConeConstraint
  * that the back-end does not take; a cone is never dropped silently. The
  * same happens on a ConeConstraint whose dimension is not valid for its
  * cone and on one with a constraints weight [see constraints_weight()]
  * other than 1. */

 [[nodiscard]] virtual bool supports_cone( const ConeConstraint & c ) const {
  return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the primal solution of the last compute(), by column
 /** Writes in \p x the value of each column in the solution, in the
  * natural format of write_var_solution(), i.e., x[ i ] is the value of the
  * ColVariable of the i-th column [see variable_with_index()]; with no
  * solution it throws as get_var_solution() does. GRBMILPSolver,
  * CPXMILPSolver, HiGHSMILPSolver, SCIPMILPSolver and DAQPMILPSolver read
  * it from the back-end, with nothing written in the Block, so that a
  * caller that only reads the values (say, to choose a variable to branch
  * upon) needs no lock on it, and their get_var_solution() is this method
  * followed by write_var_solution(); the base class writes the solution in
  * the Block with get_var_solution() and reads it back, with the Block
  * locked with the identity of the Solver [see Solver::id()] unless it owns
  * it already, and throws std::runtime_error if it cannot be locked (say,
  * if another entity of the same thread owns it, or read_lock()-s it). A
  * column of the back-end [see is_backend_col()] has 0 [see
  * zero_backend_cols()]. */

 virtual void get_col_solution( std::vector< double > & x );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the State of the MILPSolver: the bounds in the solver only, if any
 /** A MILPSolverState with the bounds that the solver has and the Block has
  * not [see write_col_bounds()], nullptr if there are none; a back-end
  * that gives the statuses of its columns and of its rows adds them to the
  * same State. */

 [[nodiscard]] State * get_State( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// gives the MILPSolver the bounds in the solver only of a State
 /** A MILPSolverState of this back-end replaces the bounds that the solver
  * has and the Block has not with its own [see get_State()]; any other
  * State is ignored. */

 void put_State( const State & state ) override;

 /// as put_State( const State & )
 void put_State( State && state ) override {
  MILPSolver::put_State( static_cast< const State & >( state ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling parameters
 * @{ */

 using CDASolver::set_par;  // restore the hidden overloaded methods
 using CDASolver::get_int_par;
 using CDASolver::get_dbl_par;
 using CDASolver::get_str_par;
 using CDASolver::get_vstr_par;

 /// sets an integer parameter with the given value
  /** Set the "int" parameters specific of MILPSolver, together with the
  * parameters of MILPSolver that various solver actually "listens to":
  *
  * - intThrowReducedCostException [0]: it indicates whether an exception must
  *                                     be thrown if there is an inconsistency
  *   when a reduced cost is being stored during a call to get_dual_solution()
  *   or get_dual_direction(). The reduced cost of a Variable is stored in at
  *   most one OneVarConstraint on that Variable. It may happen that a
  *   Variable has no OneVarConstraint, in which case its reduced cost will
  *   not be stored and will be lost. Usually, the reduced cost of a Variable
  *   is of interest if the Variable has a finite nonzero lower or upper
  *   bound. In this case, if a OneVariableConstraint for that Variable is not
  *   found, an exception is thrown. More specifically, there are two cases in
  *   which an exception is thrown:
  *
  *   1) The Variable is fixed to a finite nonzero value and there is no
  *      OneVarConstraint on that Variable whose lower and upper bounds are
  *      both equal to the value of that Variable.
  *
  *   2) The Variable is not fixed, it has a finite nonzero lower or upper
  *      bound and there is no OneVarConstraint on that Variable whose lower
  *      or upper bound match the bounds of the Variable.
  *
  *   The default 1 is what get_dflt_int_par() returns, i.e., the value that
  *   a ComputeConfig not giving the parameter sets; a Solver to which no
  *   ComputeConfig has been applied starts with 0. */
 void set_par( idx_type par , int value ) override;

 /// sets a double parameter with the given value
 void set_par( idx_type par , double value ) override;

 /// sets a string parameter with the given value
 void set_par( idx_type par , std::string && value ) override;

 /// sets a vector-of-string parameter with the given value
 void set_par( idx_type par , std::vector< std::string > && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// gets the number of integer parameters
 [[nodiscard]] idx_type get_num_int_par( void ) const override;

 /// gets the number of double parameters
 [[nodiscard]] idx_type get_num_dbl_par( void ) const override;

 /// gets the number of string parameters
 [[nodiscard]] idx_type get_num_str_par( void ) const override;

 /// gets the number of vector-of-string parameters
 [[nodiscard]] idx_type get_num_vstr_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// gets the default value of the specified integer parameter
 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 /// gets the default value of the specified double parameter
 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 /// returns the default value of the specified string parameter
 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 /// returns the default value of the specified vector-of-string parameter
 [[nodiscard]] const std::vector< std::string > & get_dflt_vstr_par(
  idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value of the specified integer parameter
 [[nodiscard]] int get_int_par( idx_type par ) const override;

 /// returns the value of the specified double parameter
 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 /// returns the value of the specified string parameter
 [[nodiscard]] const std::string & get_str_par( idx_type par ) const override;

 /// returns the value of the specified vector-of-string parameter
 [[nodiscard]] const std::vector< std::string > & get_vstr_par(
  idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of the int parameter with the specified name
 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 /// returns the name of the int parameter with the specified index
 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of the double parameter with the specified name
 [[nodiscard]] idx_type
 dbl_par_str2idx( const std::string & name ) const override;

 /// returns the name of the double parameter with the specified index
 [[nodiscard]] const std::string &
 dbl_par_idx2str( idx_type idx ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of the string parameter with the specified name
 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 /// Returns the name of the string parameter with the specified index
 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of the vstr parameter with the specified name
 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override;

 /// returns the name of the vstr parameter with the specified index
 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type idx )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*------------------------- PROTECTED METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// refuses the problem being loaded, throwing E( what )
 /** To be called by load_problem() of a derived class on a problem that its
  * engine does not take (e.g., quadratic rows, or integer Variable that are
  * not relaxed), on one that no back-end takes (e.g., a Variable that is
  * not a column in a quadratic row or in a ConeConstraint [see
  * read_quad_row()]), or on a Modification that makes the problem one of
  * these (e.g., a quadratic row added [see takes_quad_rows()]): the next
  * compute() loads the problem again, rather than solving what had been
  * loaded of it, so that it is refused again unless something (a
  * Modification, or a parameter such as intRelaxIntVars) has made it
  * acceptable since; that load reads the Block as it is, and the
  * Modification issued before it are ignored. */

 template< class E = std::invalid_argument >
 [[noreturn]] void refuse( const std::string & what ) {
  load_refused = true;
  throw( E( what ) );
  }

 /// true if eProgress has a handler, i.e., if progress() is to be called

 [[nodiscard]] bool follows_progress( void ) const {
  return( ! v_events[ eProgress ].empty() );
  }

 /// gives the handlers of eProgress the state of the search, if it changed
 /** To be called by the callbacks of a derived class with the incumbent and
  * the bound of the search, in the sense of the problem and with the
  * constant of the objective, and the nodes so far (-1 if not known); the
  * handlers are called only if the incumbent or the bound differ from those
  * they had last [see eProgress]. */

 void progress( double incumbent , double bound , long nodes );

 /// the Block of #v_BFS whose solution solc asks for
 /** Returns false if \p solc asks for the whole solution, otherwise true and
  * the Block of #v_BFS whose ColVariable and FRowConstraint have to be
  * written in \p sel [see write_var_solution()]; \p who is the name of the
  * method in the exception thrown on an invalid index. */

 bool selected_Blocks( Configuration * solc , const char * who ,
                       std::unordered_set< const Block * > & sel ) const;

 /// adds to sel the part of \p block that \p solc asks for
 /** \p top says whether \p block is the Block of the Solver, where a
  * "meta" \p solc is visited from \p block itself, rather than one it has
  * chosen already, where it is visited from its sub-Blocks [see
  * selected_Blocks()]. */

 void select_part( Block * block , Configuration * solc , bool top ,
                   const char * who ,
                   std::unordered_set< const Block * > & sel ) const;

/*--------------------------------------------------------------------------*/
 /// the weight of the Objective whose Function is \p f
 /** Returns the factor by which the coefficients of \p f, the Function of
  * the FRealObjective of a Block in the tree of the Block of this Solver,
  * enter the objective of the problem, i.e., the product of the weights of
  * the Objective of that Block and of its ancestors up to, and excluding,
  * the Block of this Solver [see Block::get_objective_weight()], 1 for a
  * Function that is not that of the Objective of such a Block; the
  * back-ends multiply by it whatever they take out of a Modification of
  * \p f. */

 double objective_weight( const Function * f ) const;

/*--------------------------------------------------------------------------*/
 /// the linear and the quadratic coefficient of \p var in the objective
 /** Returns the linear coefficient and the diagonal quadratic one of \p var
  * in the objective of the problem, i.e., the sums, over the FRealObjective
  * of the Block of #v_BFS whose Objective is not excluded [see
  * Solver::set_excluded_objectives()] and whose LinearFunction or
  * DQuadFunction (a QuadFunction included) has \p var, of its coefficients
  * there times the weight of the Objective [see objective_weight()]: a
  * ColVariable may be in the Objective of many Block. The sums are those of
  * the Functions as they are, whatever Modification is still to be
  * processed. */

 std::array< double , 2 > objective_coefficients( const ColVariable & var )
  const;

 /// the changes of the coefficients of the k-th Variable that \p mod removes
 /** Returns the change of the linear and of the diagonal quadratic
  * coefficient that the removal of the k-th Variable of \p mod (a
  * FunctionModVars that is not added()) makes in the objective of the
  * problem, i.e., those of the Function of \p mod times the weight of its
  * Objective [see objective_weight()]: the opposite of the coefficients
  * that the Variable had in that Function alone, the other Objective that
  * have it keeping theirs. A back-end adds them to the coefficients it
  * has, which keeps right a removal that comes in the queue after other
  * changes of the same Variable. Returns NaN for a coefficient that \p mod
  * does not carry, in which case the back-end has to fall back on
  * objective_coefficients(). */

 std::array< double , 2 > removal_deltas( const FunctionModVars * mod ,
					  Block::Index k ) const;

/*--------------------------------------------------------------------------*/
 /// the weight of the coefficient of \p var in \p con
 /** Returns the factor by which the coefficient of the Variable \p var in
  * the Constraint \p con, both in the tree of the Block of this Solver,
  * enters the problem, i.e., the product of the constraints weights [see
  * Block::get_constraints_weight( const Block * )] from the Block of \p
  * var up to the closest Block that also contains the Block of \p con, the
  * latter excluded; it is 1, with no computation, when no Block of the tree
  * has a constraints weight other than 1. The tree is that of the problem,
  * where the father of a Block is the one among whose sub-Block it is, that
  * get_f_Block() may not be: the inner Block of an easy component is in the
  * MasterProblemBlock of each BundleSolver that has it, and only one of them
  * is its father. The back-ends multiply by it whatever coefficient of a
  * row they take out of a Modification. */

 double constraints_weight( const Variable * var ,
                            const Constraint * con ) const;

/*--------------------------------------------------------------------------*/
 /// the position of a Variable just added to a LinearFunction
 /** Returns the position of \p var in \p lf, or Inf< Index >() if \p var
  * is no longer active in \p lf. The position after the one found last in
  * \p lf is tried first [see f_added_at], then \p lf is searched from its
  * end, where LinearFunction::add_variables() puts the Variable it adds:
  * the Modification adding Variable to a row arrive in the order of the
  * additions, so with no removal in between each is found in O(1) rather
  * than in the length of \p lf. A Variable active more than once in \p lf
  * gives one of its positions: the one after that found last, or else the
  * last one. */

 Index added_position( const LinearFunction & lf ,
                       const Variable * var ) const;

 /// the coefficient of a Variable just added to the row \p con
 /** Returns the coefficient of \p var in \p lf, the LinearFunction of the
  * row \p con, at its position [see added_position()], times its weight
  * [see constraints_weight()], or 0 if \p var is no longer active in
  * \p lf. */

 double added_coefficient( const LinearFunction & lf , const Variable * var ,
                           const Constraint * con ) const {
  const auto k = added_position( lf , var );
  return( k < lf.get_num_active_var() ?
          lf.get_coefficient( k ) * constraints_weight( var , con ) : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// records whether the row \p con has its lhs above its rhs
 /** A row whose lhs is above its rhs, and is not relaxed, makes the problem
  * infeasible, but in the format of sense, rhs and rngval it would read as
  * the row with the two sides swapped: it is written as an equality at its
  * rhs and recorded in f_inverted_rows, out of which it goes as soon as its
  * sides are no longer inverted, and compute() returns kInfeasible without
  * calling guts_of_compute() as long as there is one. The set is only
  * looked up when \p con is inverted or the set is not empty. */

 void track_inverted_row( const FRowConstraint * con ) {
  if( ( ! con->is_relaxed() ) && ( con->get_lhs() > con->get_rhs() ) )
   f_inverted_rows.insert( con );
  else
   if( ! f_inverted_rows.empty() )
    f_inverted_rows.erase( con );
  }

/*--------------------------------------------------------------------------*/
 /// true if the last compute() found a row with its lhs above its rhs
 /** Then it has returned kInfeasible without calling guts_of_compute(), and
  * no solution is there, whatever the back-end kept from the solve before
  * [see track_inverted_row()]. */

 [[nodiscard]] bool stopped_on_inverted_rows( void ) const {
  return( f_inverted_stop );
  }

/*--------------------------------------------------------------------------*/
 /// the sides of a row of the problem loaded
 /** Writes in \p lo and \p hi the lower and the upper side of the row
  * \p i, out of sense, rhs and rngval, - Inf< double >() and Inf< double >()
  * standing for a missing one. */

 void row_sides( int i , double & lo , double & hi ) const;

/*--------------------------------------------------------------------------*/
 /// the problem as a dense QP on its free part alone
 /** The problem written for a back-end that takes H and A dense [see
  * make_dense_qp()]: a column with equal bounds is not in it, its value
  * going to the sides of the rows and to the linear term, nor is a row with
  * both sides infinite (e.g., a relaxed one), or one with entries on fixed
  * columns alone whose value is within its sides, so that the dense
  * factorizations of the back-end are paid on the free part of the problem
  * alone (e.g., in a hierarchical QP whose levels fix the slacks of the
  * levels before them). If all the columns are fixed, all of them are in
  * it, the back-ends needing at least one. */

 struct DenseQP {
  int n = 0;                     ///< number of columns of the QP
  int m = 0;                     ///< number of rows of the QP
  std::vector< int > col;        ///< the column of MILPSolver of each one
  std::vector< int > row;        ///< the row of MILPSolver of each one
  std::vector< int > pos;        ///< the column of the QP, or -1
  std::vector< int > rpos;       ///< the row of the QP, or -1
  std::vector< double > xfix;    ///< the value of each fixed column, or 0
  std::vector< double > H;       ///< the n x n Hessian, row-major
  std::vector< double > f;       ///< the linear term
  double fconst = 0;             ///< the constant of the objective
  std::vector< double > A;       ///< the m x n rows, row-major
  std::vector< double > lb;      ///< the lower bounds of the columns
  std::vector< double > ub;      ///< the upper bounds of the columns
  std::vector< double > rl;      ///< the lower sides of the rows
  std::vector< double > ru;      ///< the upper sides of the rows
  int sign = 1;                  ///< the sign it has been made with
  double inf = 0;                ///< the infinity it has been made with
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the problem loaded as a DenseQP
 /** The objective of the QP is \f$ \frac{1}{2} x^\top H x + f^\top x +
  * f_0 \f$, \p sign times that of the problem (-1 to minimize the opposite
  * of an objective to be maximized), and a side of \p inf or more in
  * absolute value is written as \f$ \pm \f$ \p inf, the infinity of the
  * back-end. */

 void make_dense_qp( DenseQP & qp , int sign , double inf ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes again the vectors of a DenseQP after a change in place
 /** Writes again f, fconst, lb, ub, rl and ru of \p qp, made by
  * make_dense_qp() on the problem loaded, out of the data changed in place
  * since then [see updates_in_place()], in O( nonzeros + columns + rows ),
  * leaving H and A as they are; the rows of \p qp may have been put in
  * any order (row, rpos, A, rl and ru together). Returns false, changing
  * nothing, if the columns or the rows in \p qp would not be the same
  * (e.g., a column becomes fixed or stops being so, a row has both sides
  * infinite or stops having them) or if the sense of the Objective has
  * changed: \p qp is then to be made again. */

 bool refresh_dense_qp( DenseQP & qp ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the columns and the rows of a DenseQP
 /** Writes xfix, pos, col, n, rpos, row and m of \p qp, whose inf is set,
  * and, for each row of MILPSolver, its sides \p rl and \p ru and their
  * part \p shift on the fixed columns [see make_dense_qp()]. */

 void dense_qp_layout( DenseQP & qp , std::vector< double > & shift ,
                       std::vector< double > & rl ,
                       std::vector< double > & ru ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the objective, the bounds and the sides of a DenseQP
 /** Writes f, fconst, lb, ub, rl and ru of \p qp, whose columns and rows
  * are those written by dense_qp_layout() together with \p shift, \p rl
  * and \p ru, and H as well if \p hessian is true. */

 void dense_qp_vectors( DenseQP & qp , const std::vector< double > & shift ,
                        const std::vector< double > & rl ,
                        const std::vector< double > & ru ,
                        bool hessian ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the columns of MILPSolver out of those of a DenseQP

 [[nodiscard]] std::vector< double > dense_qp_x( const DenseQP & qp ,
                                                 const double * x ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the reduced costs of the columns fixed in a DenseQP
 /** Given the solution \p x and the multipliers \p pi of the rows, both on
  * the columns and rows of MILPSolver, writes in \p rc, for each column
  * that is not in \p qp, the multiplier of its bound, i.e., the component
  * of \f$ \nabla f( x ) - A^\top \pi \f$ on it, f being the objective of
  * the problem. */

 void dense_qp_fixed_rc( const DenseQP & qp , const std::vector< double > & x ,
                         const std::vector< double > & pi ,
                         std::vector< double > & rc ) const;

/*--------------------------------------------------------------------------*/
 /// MILPSolver handles a change of the weights of a sub-Block
 /** A BlockWeightMod coming from a sub-Block [see Block::set_weight()] has
  * the problem loaded again, with the new weights, as a NBModification. */

 [[nodiscard]] bool handles_weight_change( void ) const override {
  return( true );
  }

/*--------------------------------------------------------------------------*/
 /// MILPSolver applies the constraints weights [see constraints_weight()]

 [[nodiscard]] bool handles_constraints_weight( void ) const override {
  return( true );
  }

/*--------------------------------------------------------------------------*/

 /// derived-class hook performing the actual back-end solve
 /** Virtual method called by MILPSolver::compute() after the locks have
  * been acquired and any pending Modification have been processed. The
  * derived class implements only the part that is specific to its
  * underlying solver: calling the LP/MIP optimisation function, decoding
  * the return code, and storing it into f_status or the analogous member.
  *
  * The default base-class implementation returns kOK and does nothing,
  * which makes MILPSolver usable as a stand-alone class for the sole
  * purpose of keeping the matrix-based representation in sync with the
  * Block (no actual optimisation is performed). */

 virtual int guts_of_compute( void ) { return( kOK ); }

/*--------------------------------------------------------------------------*/
 /// gives the back-end a limit on the value of the solutions of a MIP
 /** Called by MILPSolver::compute() before guts_of_compute() for a MIP
  * that has been given an estimate of its optimal value [see
  * set_value_estimate()], with \p limit the value (the constant of the
  * objective included) that the optimum is not worse than, already made
  * weaker by the accuracy of the Solver: an upper one when minimizing, a
  * lower one when maximizing. The back-end is to discard the solutions
  * worse than \p limit (say, by a cutoff of its search). Returns true if
  * the limit has been given, in which case reset_objective_limit() is
  * called after the solve; false (as the base class does) if the back-end
  * has no such limit, or if it has one already that is not weaker. */

 virtual bool set_objective_limit( double limit ) { return( false ); }

/*--------------------------------------------------------------------------*/
 /// gives back the limit that set_objective_limit() has changed

 virtual void reset_objective_limit( void ) {}

/*--------------------------------------------------------------------------*/
 /// gives set_objective_limit() the limit out of the estimate \p v
 /** Calls set_objective_limit() with \p v, the end of the estimate that the
  * optimum is not worse than [see set_value_estimate()], made weaker by the
  * accuracy [see compute()], and returns the limit if it has been given,
  * NaN if not; NaN, without calling it, if \p v is not finite or the
  * problem has no objective sense. */

 double set_objective_limit_of( OFValue v );

 /// the accuracy of the Solver at the value \p v of the objective
 /** The largest of \f$ 10^{-6} \max \{ 1 , | v | \} \f$, of dblRelAcc
  * times \f$ \max \{ 1 , | v | \} \f$ and of dblAbsAcc, the last two
  * if finite and positive: what set_objective_limit_of() weakens the
  * estimate by, and two values of the objective closer than this are taken
  * as the same. */

 [[nodiscard]] double objective_slack( double v ) const;

/*--------------------------------------------------------------------------*/
 /// how far a solution with no proof of optimality is from optimal
 /** Called by MILPSolver::compute() after guts_of_compute() has given
  * kLowPrecision on a continuous problem: the gap between the value of the
  * solution and the best bound on the optimal value that the back-end has
  * for it, NaN if it has none. The default is get_ub() - get_lb() if both
  * are finite; a back-end whose bounds of such a solution are infinite may
  * measure it otherwise, say, out of the dual values of the solution. */

 virtual double low_precision_gap( void );

/*--------------------------------------------------------------------------*/
 /// whether the gap of the solution is within the accuracy asked
 /** True if g = low_precision_gap() is finite and
  * \f$ g \leq \epsilon_r \max \{ 1 , | v | \} \f$, with
  * \f$ \epsilon_r \f$ = dblRelAcc and v the value of the solution, or
  * \f$ g \leq \epsilon_a \f$ = dblAbsAcc, each test only if its accuracy
  * is finite and positive [see Solver.h]. */

 [[nodiscard]] bool within_accuracy( void );

/*--------------------------------------------------------------------------*/
 /// how the back-end may solve once more a continuous problem
 /** Called by MILPSolver::compute() when guts_of_compute() has given
  * kLowPrecision on a continuous problem (no integer Variable, or
  * intRelaxIntVars != 0) and the gap of the solution is beyond the accuracy
  * asked [see within_accuracy()]. With \p set == true the back-end changes
  * what it needs for one more solve, which compute() then makes by calling
  * guts_of_compute() again, and returns true; false if it has nothing to
  * change, in which case nothing is solved again. With \p set == false,
  * called after that solve, it gives back what it has changed. The default
  * returns false. */

 virtual bool low_precision_retry( bool set ) { return( false ); }

/*--------------------------------------------------------------------------*/
 /// answers compute() from the optimal basis of the last solve, if it can
 /** Called by MILPSolver::compute() in place of guts_of_compute() when
  * intCertifyBasis allows it and the Modification processed since the last
  * compute() have changed nothing but the sides of the rows and the bounds
  * of the columns; the derived class still checks that its last solve has
  * left an optimal basis of the problem as it is now, but for the bounds.
  * It returns kOK if that basis is optimal under the new bounds, kCutOff
  * if the value of its dual solution reaches the cutoff, both with the
  * results available as after guts_of_compute(), and kUnEval if it has
  * answered nothing, in which case compute() calls guts_of_compute(). The
  * default returns kUnEval. */

 virtual int certify_bounds( void ) { return( kUnEval ); }

/*--------------------------------------------------------------------------*/
 /// what the last optimal solve of an LP has left [see move_basis()]
 /** The columns and the rows of the back-end, the rows by their activity
  * \f$ r = A x \f$ within the sides \f$ [ r^l , r^u ] \f$, each with its
  * value, its dual value (the reduced cost of a column, the multiplier of
  * a row, both with the sign of the back-end), its bounds and its status
  * in the basis; the basic variables, in the order of the factorization of
  * the back-end; the value of the objective, without constant_value. */

 struct BasisCert {
  /// the status of a column or of a row in the basis
  enum Status : char {
   kBasic ,    ///< basic
   kAtLower ,  ///< nonbasic at its lower bound (lhs)
   kAtUpper ,  ///< nonbasic at its upper bound (rhs)
   kFree ,     ///< nonbasic, free, where it is
   kOther      ///< any other status, which may not move
   };

  bool ready = false;  ///< the fields below are valid
  double obj = 0;      ///< the value of the back-end, no constant_value
  std::vector< double > col_value , col_dual , col_lower , col_upper ,
                        col_cost;
  std::vector< double > row_value , row_dual , row_lower , row_upper;
  std::vector< char > col_status , row_status;
  /// the basic variables: j >= 0 the column j, j < 0 the row - j - 1
  std::vector< int > basic;
  };

/*--------------------------------------------------------------------------*/
 /// moves the basis kept in f_cert to the bounds the back-end has now
 /** The bounds now, \p cl and \p cu of the columns and \p rl and \p ru of
  * the rows, are compared with those in f_cert. Each nonbasic variable
  * whose bounds have changed moves to its new bound on the side of its
  * status, which keeps the basis dual feasible if that bound is finite,
  * the bounds are not inverted and the sign of the dual value is that of
  * the side (with \p sgn 1 for a minimization and -1 for a maximization,
  * up to \p dtol), or which a variable fixed by its bounds needs not; a
  * free one stays where it is, if it is within its new bounds and its dual
  * value is 0 up to \p dtol. A bound at least \p inf in absolute value
  * is infinite. With \f$ \Delta x_N \f$ and \f$ \Delta r_N \f$ the
  * moves of the nonbasic columns and rows, the basic ones move by the
  * solution \f$ w \f$ of
  * \f[
  *   B w = \Delta r_N - A_N \Delta x_N
  * \f]
  * where \f$ A_N \f$ are the nonbasic columns and the right-hand side
  * has \f$ \Delta r_i \f$ in each nonbasic row \f$ i \f$: the basic
  * column in position \f$ k \f$ moves by \f$ w_k \f$, the basic row in
  * position \f$ k \f$ by \f$ - w_k \f$. \p column subtracts from its
  * last argument \f$ A_j \Delta x_j \f$ for the columns and the moves it
  * is given; \p solve turns its first argument, indexed by row, into
  * \f$ w \f$, indexed by position in f_cert.basic, as the factorization
  * of the back-end does if the logical variable of row \f$ i \f$ has the
  * column \f$ e_i \f$ and is \f$ - r_i \f$ up to a constant. Both
  * return false if they cannot do it.
  *
  * Returns 1 if the basic variables are within their new bounds, up to
  * \p ptol, i.e., the basis is still optimal: f_cert then holds the new
  * solution, its value and the new bounds, which \p cl, \p cu, \p rl and
  * \p ru are swapped with. Returns 2 if they are not, \p value being then
  * the value of the basic solution, which is that of the dual solution of
  * the basis, hence a lower bound for a minimization (an upper one for a
  * maximization), without constant_value; if \p x is not nullptr, it
  * gets the values of the columns in the basic solution. Returns 0 if the
  * basis is not dual feasible under the new bounds, and -1 if f_cert is
  * not that of a model of these sizes or \p column or \p solve has
  * failed; f_cert is not changed in these three cases. */

 int move_basis( std::vector< double > & cl , std::vector< double > & cu ,
                 std::vector< double > & rl , std::vector< double > & ru ,
                 double sgn , double inf , double ptol , double dtol ,
                 const std::function< bool( const std::vector< int > & ,
                                            const std::vector< double > & ,
                                            std::vector< double > & ) > &
                 column ,
                 const std::function< bool( std::vector< double > & ,
                                            std::vector< double > & ) > &
                 solve , double & value ,
                 std::vector< double > * x = nullptr );

/*--------------------------------------------------------------------------*/
 /// the bounds of the problem loaded, as the Block has them now
 /** Writes in \p cl and \p cu the bounds of the columns and in \p rl and
  * \p ru the sides of the rows [see row_bounds()] that the Block has now,
  * in the order of the problem loaded [see problem_columns_rows()] and
  * with the Modification already processed, \p inf (with its sign)
  * standing for an infinite one. This is for a back-end that loses the
  * factorization of the kept basis when it digests the Modification in
  * its own model [see move_basis()], and that checks, when it keeps the
  * basis, that the bounds of its model are these. Returns false if the
  * problem loaded has not \p nc columns and \p nr rows. */

 bool problem_bounds( std::size_t nc , std::size_t nr , double inf ,
                      std::vector< double > & cl ,
                      std::vector< double > & cu ,
                      std::vector< double > & rl ,
                      std::vector< double > & ru ) const;

/*--------------------------------------------------------------------------*/
 /// the sides and the status of a row written with a slack column
 /** For a back-end that writes the row \f$ r = a x \f$ of the Block as the
  * equality \f$ a x + \alpha s = \rho \f$, with a column
  * \f$ s \in [ s^l , s^u ] \f$ of its own (e.g., GUROBI with a ranged
  * row), writes in \p lo and \p hi the sides of \f$ r = \rho - \alpha s \f$,
  * a bound of \f$ s \f$ at least \p inf in absolute value being infinite,
  * and returns the status [see BasisCert] that the row has when
  * \f$ s \f$ has the status \p st, the two bounds swapping if
  * \f$ \alpha > 0 \f$. The column of \f$ \alpha s = \rho - r \f$ is
  * \f$ e_i \f$, as move_basis() wants that of the logical variable of the
  * row: a solve with a factorization that has the column \f$ \alpha e_i \f$
  * for \f$ s \f$ gives in its position the move of \f$ s \f$, which times
  * \f$ \alpha \f$ is the one move_basis() takes. \p alpha must not be 0. */

 static char slack_row( double rho , double alpha , double sl , double su ,
                        double inf , char st , double & lo , double & hi );

/*--------------------------------------------------------------------------*/
 /// adds the time from its construction to its destruction to a phase
 /** The wall-clock time from the construction of the object to its
  * destruction is added to the phase of the MILPSolver [see
  * get_phase_time()], unless the phase is already being timed by another
  * PhaseTimer (e.g., a load_problem() within compute()), so that no time
  * is counted twice. With time == false nothing is added, and the phase is
  * not timed while the object lives (e.g., the solution read within
  * compute(), whose time is in ePhaseCompute already). */

 class PhaseTimer {
 public:
  PhaseTimer( MILPSolver & s , phase_type p , bool time = true ) :
   f_s( s ) , f_p( p ) , f_on( ( s.f_phase_depth[ p ]++ == 0 ) && time ) {
   if( f_on )
    f_start = std::chrono::steady_clock::now();
   }

  ~PhaseTimer() {
   using sec = std::chrono::duration< double >;
   if( f_on )
    f_s.f_phase_time[ f_p ] +=
     sec( std::chrono::steady_clock::now() - f_start ).count();
   --f_s.f_phase_depth[ f_p ];
   }

  PhaseTimer( const PhaseTimer & ) = delete;
  PhaseTimer & operator=( const PhaseTimer & ) = delete;

 private:
  MILPSolver & f_s;   ///< the MILPSolver
  phase_type f_p;     ///< the phase
  bool f_on;          ///< false if the phase was already being timed
  std::chrono::steady_clock::time_point f_start;  ///< the construction
  };

/*--------------------------------------------------------------------------*/
 /// calls f(), adding the time of the call to the phase p
 /** What f() returns is returned; a derived class wraps with it the calls
  * of the library of its back-end that set it up (ePhaseSetup) and that
  * solve (ePhaseSolve), e.g., timed( ePhaseSolve , [ & ] { return(
  * GRBoptimize( model ) ); } ). */

 template< class F >
 decltype( auto ) timed( phase_type p , F && f ) {
  PhaseTimer timer( *this , p );
  return( std::forward< F >( f )() );
  }

/*--------------------------------------------------------------------------*/
 /// the seconds elapsed since the start of the current compute()
 /** The start is that of the last compute() that did not find f_keep_start
  * set [see time_left()]. */

 double time_spent( void ) const {
  const std::chrono::duration< double > el =
   std::chrono::steady_clock::now() - f_compute_start;
  return( el.count() );
  }

/*--------------------------------------------------------------------------*/
 /// what is left of the time limit \p limit to the current compute()
 /** Returns \p limit minus the seconds elapsed since the start of the
  * current compute() [see time_spent()] and minus the f_time_reserve
  * seconds kept aside, not below 0, and \p limit itself if it is not
  * finite: a derived class gives it as the time limit of each solve of its
  * back-end, so that dblMaxTime bounds the whole compute() [see compute()]
  * however many solves it runs. */

 double time_left( double limit ) const {
  if( ! ( limit < Inf< double >() ) )
   return( limit );
  return( std::max( limit - time_spent() - f_time_reserve , 0.0 ) );
  }

/*--------------------------------------------------------------------------*/
 /// scatter a LinearFunction into a CSR row of (index, value) buffers
 /** Iterate over the (variable, coefficient) pairs of \p lf and push,
  * into the back of \p out_ind / \p out_val, the (back-end column
  * index, coefficient) of every term whose variable is currently
  * registered with the underlying model. The mapping from
  * ColVariable * to back-end column index is provided by the callable
  * \p idx_fn (typically the derived solver's `*_index_of_variable`
  * member, wrapped in a lambda). Terms pointing at variables that are
  * not registered (\p idx_fn returns Inf<int>()) are silently skipped:
  * the back-end is then free to assume the row touches only declared
  * columns, which mirrors the per-row handling that the legacy
  * implementations of add_dynamic_constraint() were performing inline.
  * \p out_ind and \p out_val are not cleared, so the helper can be
  * called repeatedly to concatenate the rows of a batch into a single
  * pair of buffers (in conjunction with a separate rmatbeg vector).
  *
  * The coefficients of a row are multiplied by their weight [see
  * constraints_weight()], hence the helper is a member. It is inline so that
  * the resulting code is identical to the hand-rolled loop the derived
  * solvers were carrying around, and a template so the
  * LinearFunction-iteration boilerplate is stated once and the per-back-end
  * idx_fn stays a zero-overhead abstraction. */

 template< typename IdxFn >
 inline void scatter_lf_to_csr( const LinearFunction * lf , IdxFn && idx_fn ,
                                std::vector< int > & out_ind ,
                                std::vector< double > & out_val ) const {
  const auto con = memo_cast< const Constraint * >( lf->get_Observer() );
  for( auto & el : lf->get_v_var() )
   if( auto idx = idx_fn( el.first ) ; idx < Inf< int >() ) {
    out_ind.push_back( idx );
    out_val.push_back( con ? el.second * constraints_weight( el.first , con )
                           : el.second );
    }
  }

/*--------------------------------------------------------------------------*/
/*---------------- VARIABLE AND CONSTRAINT TRACKING VECTORS ----------------*/
/*--------------------------------------------------------------------------*/

 using var_int = std::pair< const ColVariable * , int >;
 using int_var = std::pair< int , const ColVariable * >;
 using con_int = std::pair< const FRowConstraint * , int >;
 using int_con = std::pair< int , const FRowConstraint * >;
 using var_int_int = std::tuple< const ColVariable * , int , int >;
 using con_int_int = std::tuple< const FRowConstraint * , int , int >;
 using c_v_coeff_pair = DQuadFunction::c_v_coeff_pair;
 using mat_indices = std::pair< int , int >;

 /** @name Variable and Constraint dictionaries
  *
  * The following vectors are used in order to keep track between the
  * Variables and Constraints of the Block and the constraint matrix.
  *
  *  - svar_to_idx, scon_to_idx : vectors of tuples that store 1) the
  *    address of the first element of each run of static variables and
  *    constraints, respectively, 2) the corresponding index in constraint
  *    matrix (column or row) and 3) the number of elements in the run. A run
  *    is a set of elements of a group that are contiguous in memory: a group
  *    that is a single array is one run, a group made of many arrays (e.g.,
  *    a std::vector of std::vector) has one run per array.
  *    The vectors are kept sorted in ascending order by address.
  *
  *  - dvar_to_idx, dcon_to_idx : vectors of pairs that store the addresses
  *    of all the dynamic variables and constraints respectively and the
  *    corresponding index in constraint matrix. and are stored in an
  *    ascending. The vectors are kept sorted in ascending order by address.
  *
  *  - idx_to_svar, idx_to_scon : vectors of pairs that store the indices
  *    of columns and rows, respectively, of the constraint matrix and the
  *    address of the corresponding (run of) static variables and
  *    constraints. The vectors are kept sorted in ascending order by index.
  *
  *  - idx_to_dvar, idx_to_dcon : vectors that store the addresses of dynamic
  *    variables and constraints, respectively. The element at idx_to_d*[ i ]
  *    has index ( i + static_*s ), that is, it is the column/row
  *    ( i + static_*s ) of the constraint matrix. A column or a row of
  *    the back-end [see is_backend_col()] has nullptr.
  *
  *  - svar_to_bound : a OneVarConstraint * associated to each static
  *    variable (nullptr if it has none), in the order of the columns, so that
  *    the reduced costs are written without looking for the bounds among the
  *    active stuff of each variable [see get_column_bounds()]. If the option
  *    intSingleBound is set to 1, each variable has at most one.
  *
  *  - dvar_to_bound : the same for the dynamic variables, in the order of
  *    idx_to_dvar (nullptr for a reserved column).
  *
  *  - m_more_bounds : the other OneVarConstraint * of the few variables that
  *    have more than one, by variable rather than by index, so that it stays
  *    valid when a dynamic variable is removed and the indices shift. With
  *    one pointer per column the memory of a problem with many columns is
  *    the same as with intSingleBound.
  *
  * Using these vectors of pair we can at any time locate the index of each
  * constraint and variable within the constraint matrix, and viceversa.
  * Note that the Block stores static variables and constraints grouped, so
  * the vectors that store addresses of static elements contain the address
  * of the first element of each group. The methods that use these vectors
  * need to be aware of that.
  * @{ */

 std::vector< var_int_int > svar_to_idx; ///< from static variable to index
 std::vector< int_var > idx_to_svar;     ///< from index to static variable

 std::vector< con_int_int > scon_to_idx; ///< from static constraint to index
 std::vector< int_con> idx_to_scon;      ///< from index to linear static row

 std::vector< var_int > dvar_to_idx;     ///< from dynamic variable to index
 std::vector< const ColVariable * > idx_to_dvar;
                                         ///< from index to dynamic variable

 std::vector< con_int > dcon_to_idx;     ///< from dynamic constraint to index
 std::vector< const FRowConstraint * > idx_to_dcon;
                                        ///< from index to dynamic constraint

 std::vector< OneVarConstraint * > svar_to_bound;
                                         ///< from static variable to bound
 std::vector< OneVarConstraint * > dvar_to_bound;
                                         ///< from dynamic variable to bound

 std::vector< int > v_prev_col;  ///< previous index of each column, or -1
 std::vector< int > v_prev_row;  ///< previous index of each row, or -1
 int prev_numcols = 0;           ///< columns of the previous problem
 int prev_numrows = 0;           ///< rows of the previous problem

 /// true if v_prev_col and v_prev_row map the problem of now to the one of
 /// the last consumed_changes(), and are composed with each change
 bool f_prev_current = false;

 /** @name The matrix kept up to date in place
  * With the matrix kept by columns [see structure_tracked()], the rows and
  * the columns added and removed change the dictionaries and the vectors at
  * once, and the matrix at the end of the queue, in one pass [see
  * apply_pending_structure()]: in between, the columns of the matrix are
  * those of f_csc_cols, the first f_alive_cols of which are still there
  * (the columns after them are new), and so for the rows.
  * @{ */

 bool f_csc_track = false;       ///< true if the matrix is kept up to date
 int f_csc_cols = 0;             ///< columns of the matrix
 int f_csc_rows = 0;             ///< rows of the matrix
 int f_alive_cols = 0;           ///< of them, those still there
 int f_alive_rows = 0;           ///< of them, those still there
 std::vector< int > f_csc_colmap;  ///< index now of each, -1 if removed
 std::vector< int > f_csc_rowmap;  ///< (both empty if the identity)
 std::vector< int > f_dirty_rows;  ///< rows of the matrix to read again

 /// an entry of a column added in a row of the matrix, in the indices of
 /// now, waiting for the end of the queue
 struct PendingEntry {
  int row;     ///< the row
  int col;     ///< the column
  double val;  ///< the coefficient
  };

 std::vector< PendingEntry > f_pend_ents;  ///< in the order they came

 /// true within a process_modifications() that changes the structure of
 /// a back-end that reloads in place [see updates_structure_in_place()]
 bool f_in_place_structure = false;

/** @} ---------------------------------------------------------------------*/

 /// the batches of batch_leaf(), and the Modification they point into
 std::vector< const FunctionMod * > f_bfmods;
 std::vector< const OneVarConstraintMod * > f_bbmods;
 std::vector< const RowConstraintMod * > f_brmods;
 std::vector< const VariableMod * > f_bvmods;
 std::vector< const FRowConstraint * > f_brows;
 std::vector< sp_Mod > f_held;

 /// the batch of batch_columns(): the groups, and their Variable in order
 std::vector< const GroupModification * > f_bcols;
 std::vector< Variable * > f_bcvars;

 /// the batch of batch_removals(): the rows, and how many are quadratic
 std::vector< const FRowConstraint * > f_brmv;
 int f_brmv_nquad = 0;

 /// the ConeConstraint of the problem, by slot [see cone_slot()]
 /** A slot is the index of a ConeConstraint for the back-end; the slot of
  * a removed ConeConstraint is nullptr and goes in #v_cone_free, to be
  * taken by the next ConeConstraint added. */
 std::vector< ConeConstraint * > v_cone;

 /// the slot of each ConeConstraint of the problem
 std::unordered_map< const ConeConstraint * , int > m_cone_slot;

 /// the free slots of #v_cone
 std::vector< int > v_cone_free;

 /// the ConeConstraint added by the queue being processed
 std::vector< ConeConstraint * > f_cadd;

 /// the ConeConstraint changed, relaxed or enforced by the queue
 std::unordered_set< ConeConstraint * > f_cchg;

 /// the ConeConstraint removed by the queue
 /** They are owned by their BlockModRmv, which the entries of #f_cheld keep
  * alive until the end of the queue, so that their addresses cannot be
  * taken by a new ConeConstraint meanwhile. */
 std::unordered_set< const ConeConstraint * > f_crmv;

 /// the entries of the queue containing a removal of ConeConstraint
 std::vector< sp_Mod > f_cheld;

 /// whether the last Modification processed removed ConeConstraint
 bool f_cone_rmv = false;

 /// the bounds of a variable beyond the one in svar_to_bound/dvar_to_bound
 std::unordered_map< const ColVariable * ,
                     std::vector< OneVarConstraint * > > m_more_bounds;

/** @} ---------------------------------------------------------------------*/
/*--------------------- FIELDS FOR PROBLEM DESCRIPTION ---------------------*/
/*--------------------------------------------------------------------------*/
 /** @name MILP problem description
  *
  * The following fields are used to describe the MILP problem in the
  * standard "sparse matrix as a vector of doubles + two vectors of int,
  * plus vectors for costs, bounds and lhs/rhs of constraints" format.
  *
  * #matbeg, #matcnt, #matind and #matval define the (sparse) constraint
  * matrix associated to linear constraints by its nonzero coefficients.
  * These are grouped by column in the array matval. The nonzero elements
  * of every column must be stored in sequential locations in this array
  * with matbeg[ j ] containing the index of the beginning of column j
  * and matcnt[ j ] containing the number of entries in column j.
  * The components of matbeg must be in ascending order. For each k,
  * matind[ k ] specifies the row number of the corresponding coefficient,
  * matval[ k ].
  *
  * NOTE: the above mentioned structures are grouped by column when no
  * quadratic constraint is in the initial load of the model. Otherwise,
  * the representation is switched to the rows.
  *
  * For a quadratic constraint i, we separtely store all the nonzeros linear
  * terms in the above mentioned matbeg, matcnt, ... structures (grouped by
  * rows). The quadratic part of the constraint is instead represented with a
  * map< mat_indices , double > stored in the i-th position of the vector
  * q_part.
  *
  * The same procedure is applied for the objective function, with the
  * linear coefficients stored in objective, the diagonal coefficients of the
  * quadratic matrix stored in q_objective and the off-diagonal ones stored
  * using three
  * vectors ndq_rowind, ndq_colind, ndq_objective.
  * @{  */

 /** Pointers to the currently registered Block and all its descendants
  * arranged along a BFS order. Sub-Blocks listed in
  * Solver::get_excluded_blocks() are excluded from #v_BFS during
  * load_problem() (along with their entire subtree, by virtue of the
  * BFS naturally pruning at the excluded root): they are invisible to
  * every method that traverses the attached Block through #v_BFS. */
 std::vector< Block * > v_BFS;

 /** The same Block pointers as #v_BFS, stored for constant-time membership
  * queries while constructing and updating the MILP matrix. */
 std::unordered_set< Block * > BFS_set;

 /** The weight with which the Objective of each Block of #v_BFS enters the
  * problem [see objective_weight()], for those whose weight is not 1: it is
  * computed going down the tree in load_problem(), each Block having that
  * of its father times its own, and the Block of this Solver 1. */
 std::unordered_map< const Block * , double > f_obj_weight;

 /// true if a Block of #v_BFS below the Block of this Solver has a
 /// constraints weight other than 1 [see constraints_weight()]
 bool f_cons_weighted = false;

 /// the father of each Block of #v_BFS in the problem, the Block of this
 /// Solver excluded; it is there only if f_cons_weighted
 /** It is the Block among whose sub-Block it is, which get_f_Block() may not
  * be [see refresh_weights()]. */
 std::unordered_map< const Block * , const Block * > f_BFS_father;

 /// the constraints weight of a Block in a Block [see
 /// constraints_weight()], by pair of Block, as it is asked
 mutable std::map< std::pair< const Block * , const Block * > , double >
  f_cons_weight_cache;

 /// buffers of the scan of the columns, kept for the whole load
 /** Each column is scanned with these rather than with containers of its
  * own [see scan_variable()]: the rows it is active in, when there are
  * quadratic rows, and the bounds it has. */
 std::vector< FRowConstraint * > f_scan_rows;
 std::vector< OneVarConstraint * > f_scan_bounds;

 /// the bounds of the columns, read from the groups at the load
 /** The OneVarConstraint of the groups of the Block of the problem, by
  * their Variable, which are the bounds that its active stuff has [see
  * cast_bound()]: f_load_bound has the first one of each Variable, and
  * f_load_bounds the Variable that have more than one, whose order is
  * that of the active stuff. A column is then given its bounds with one
  * lookup, rather than with a scan of all the rows it is active in. Both
  * are emptied at the end of the load. */
 std::unordered_map< const Variable * , OneVarConstraint * > f_load_bound;
 std::unordered_set< const Variable * > f_load_bounds;

 /// the position found last by added_position() in each LinearFunction
 /** Only a hint, which added_position() checks before using: a stale one,
  * e.g., after a removal, only costs the search it would have made. Emptied
  * by load_problem(). */
 mutable std::unordered_map< const LinearFunction * , Index > f_added_at;

 std::string prob_name;    ///< problem name
 std::string output_file;  ///< output file

 /** An integer that specifies the number of columns in the constraint matrix,
  * i.e., those of the ColVariable plus the ones of the back-end [see
  * is_backend_col()]. */
 int numcols{};

 /** An integer that specifies the number of rows in the constraint matrix,
  * not including the objective function or bounds on the variables, i.e.,
  * those of the FRowConstraint plus the ones of the back-end [see
  * is_backend_row()]. */
 int numrows{};

 /** An integer that specifies the number of quadratic rows in the set of
  * constraints, not including the objective function or bounds on the
  * variables. */
 int numquadrows{};

 /** An integer that specifies the number of nonzero coefficients outside
  * the diagonal of the quadratic objective matrix. */
 int numnnzq{};

 /** An integer that specifies whether the problem is a minimization or
  * maximization problem. */
 int objsense{};

 /// A double that specify the summation of the constant terms of all blocks.
 OFValue constant_value{};

 /** The Variable of the rows and of the Objective that are not columns of
  * the problem, each with the value it had when the problem was loaded
  * [see outside_changed()], once per term. */
 std::vector< std::pair< const ColVariable * , double > > f_out_vars;

 /** The sum of the terms in Variable that are not columns of each row that
  * has some, by which its sides are shifted [see read_row_sides()]. */
 std::unordered_map< const FRowConstraint * , double > f_out_shift;

 /** The Function of the rows and of the Objective that have terms in
  * Variable that are not columns [see outside_terms_change()]. */
 std::unordered_set< const Function * > f_out_fun;

 /** An array of length at least numcols containing the linear objective
  * function coefficients. */
 std::vector< double > objective;

 /** An array of length numcols containing the quadratic coefficients along
  * the diagonal of the quadratic objective matrix. */
 std::vector< double > q_objective;

 /** An array of length numnnzq containing the quadratic coefficients outside
  * the diagonal of the quadratic objective matrix. */
 std::vector< double > ndq_objective;

 std::vector< int > ndq_rowind; ///< row of each quadratic coefficient
 std::vector< int > ndq_colind; ///< column of each quadratic coefficient

 /** An array of length at least numrows containing the righthand side value
  * for each constraint in the constraint matrix. */
 std::vector< double > rhs;

 /** An array of length at least numrows containing the range value of each
  * ranged constraint. Ranged rows are those designated by 'R' in the sense
  * array. If the row is not ranged, the rngval array entry is ignored.
  * If rngval[ i ] > 0, then row i activity is in
  * [ rhs[ i ] , rhs[ i ] + rngval[ i ] ], while if rngval[ i ] <= 0 then
  * row i activity is in [ rhs[ i ] + rngval[ i ] , rhs[ i ] ]. A row whose
  * lhs is above its rhs is not ranged, but an equality at its rhs [see
  * track_inverted_row()]. */
 std::vector< double > rngval;

 /// the FRowConstraint whose lhs is above their rhs [see
 /// track_inverted_row()]
 std::unordered_set< const FRowConstraint * > f_inverted_rows;

 /// true if the last compute() stopped on f_inverted_rows
 bool f_inverted_stop = false;

 /** An array of length at least numrows containing the sense of each
  * constraint in the constraint matrix. */
 std::vector< char > sense;

 // Linear constraints container
 std::vector< int > matbeg;     ///< Beginnings of constraint matrix columns
 std::vector< int > matcnt;     ///< Sizes of constraint matrix columns
 std::vector< int > matind;     ///< Indices of rows for each coefficient
 std::vector< double > matval;  ///< All nonzero coefficients

 /* Quadratic constraints container */

 // Linear coefficients (already stored in matbeg,...)

 // Quadratic coefficients
 std::vector< std::map< mat_indices , double > > q_part;

 /** An array of length at least numcols containing the lower bound on each
  * of the variables. */
 std::vector< double > lb;

 /** An array of length at least numcols containing the upper bound on each
  * of the variables. */
 std::vector< double > ub;

 /** An array of length numcols containing the type of each column in
  * the constraint matrix. Possible values:
  *
  * | Value | Type of variable |
  * | :---: | ---------------- |
  * |  'C'  | continuous       |
  * |  'B'  | binary           |
  * |  'I'  | general integer  |
  * |  'S'  | semi-continuous  |
  * |  'N'  | semi-integer     | */
 std::vector< char > xctype;

 /// if true, use Variable/Constraint custom names
 bool use_custom_names = true;

 /// how to handle the integrality of integer Variable
 /**< 0 = solve as MILP, 1 = MILP engine on the relaxed problem, 2 = LP
  * with explicit user-cut separation loop; see the comments to the
  * intRelaxIntVars parameter for details. */
 int relax_int_vars = 0;

 /// parameter for deciding if/when cut separation is done; see intCutSepPar
 unsigned char CutSepPar = 0;

 /// maximum number of LP cut separation passes (see intMaxCutPasses)
 int max_cut_passes = 1000;

 /// simplex iterations before the interior point method (see intIPMFallback)
 int ipm_fallback = 0;

 /// whether the memory of the back-end is freed (see intFreeWorkspace)
 bool free_ws = false;

 /// compute() in a row the last optimal basis may answer (intCertifyBasis)
 int certify_basis = 0;

 /// compute() in a row answered so far by certify_bounds()
 int f_cert_run = 0;

 /// no Modification but of bounds since the last compute()
 bool f_bounds_only = false;

 /// the costs in the solver are not those of the Block [see
 /// write_obj_coefs()]
 bool f_obj_written = false;

 /// compute() answered by certify_bounds() [see get_num_certified()]
 long f_num_certified = 0;

 BasisCert f_cert;  ///< the basis certify_bounds() works from

 /// what the last compute() has got from f_cert
 /** 0 nothing, i.e., the results are those of the back-end, 1 the optimal
  * solution kept in f_cert, 2 the dual bound f_cert_bound of the kept
  * basis, the dual solution being the kept one. */
 int f_cert_answer = 0;

 /// the bound of f_cert_answer == 2, constant_value included
 double f_cert_bound = 0;

 /// compute() that ran the back-end [see get_num_solved()]
 long f_num_solved = 0;

 /// compute() with the limit of the estimate [see get_num_estimate_limits()]
 long f_num_est_limits = 0;

 /// compute() solved again without it [see get_num_estimate_retries()]
 long f_num_est_retries = 0;

 /// compute() solved once more [see get_num_low_precision_retries()]
 long f_num_low_precision_retries = 0;

 /// the end of the estimate that the optimum is not worse than, for the
 /// next compute(), NaN if none [see set_value_estimate()]
 OFValue f_est_end = std::numeric_limits< OFValue >::quiet_NaN();

 /// whether the safe bound is computed (see intSafeBound)
 bool safe_bound = false;

 /// whether the search of a MIP is kept (see intReoptimize)
 bool reoptimize = true;

 /// the safe bound of the last compute() [see get_safe_bound()]
 double f_safe_bound = std::numeric_limits< double >::quiet_NaN();

 /// whether the last write_dual_solution() has written the duals of the
 /// rows, which it does before the reduced costs [see check_kkt()]
 bool f_rows_dual_written = false;

 /// bounds of columns in the solver only, intersected with those of the
 /// Block by get_problem_bounds() [see write_col_bounds()]
 std::unordered_map< const ColVariable * , std::array< double , 2 > >
  f_col_bounds;

 /// objective coefficient removal tolerance (see dblObjRemovalTol)
 double obj_removal_tol = 1e-12;

 /// tolerance of the check of the optimality conditions (see dblKKTTol)
 double kkt_tol = 0;

 /// whether the problem loaded last was refused [see refuse()]
 bool load_refused = false;

 /// tolerance of the check of a solution that the back-end may have got wrong
 /** Cleared by compute() before guts_of_compute(), and set by a derived
  * class whose back-end has returned a solution that it does not trust:
  * compute() then checks the optimality conditions as with dblKKTTol, with
  * the larger of the two tolerances, and gives kError if they fail; a
  * back-end that may set it says so [see may_check_solution()]. */
 double check_tol = 0;

 /// integrality tolerance, when the back-end has none (see dblIntFeasTol)
 double int_feas_tol = 1e-5;

 /// the largest queue changed in place (see dblMaxInPlaceQueue)
 double max_in_place_queue = 0.1;

 /// the residuals of the last check [see get_kkt_residuals()]
 std::array< double , 3 > kkt_residuals = {
  std::numeric_limits< double >::quiet_NaN() ,
  std::numeric_limits< double >::quiet_NaN() ,
  std::numeric_limits< double >::quiet_NaN() };

 /// the rows of the pool [see separate_in_callback()]
 std::vector< const FRowConstraint * > v_cut_pool;

 /// the set of Variable each row of v_cut_pool is written on
 std::vector< Index > v_cut_support;

 /// the position of each row of the pool in v_cut_pool
 std::unordered_map< const FRowConstraint * , Index > m_cut_pool;

 /// the index of each set of Variable some row of the pool is written on
 std::map< std::vector< const Variable * > , Index > m_cut_supports;

 /// SMS++-semantic value of intLogVerb captured at set_par() time
 /**< Mirrors the value most recently set via set_par( intLogVerb , v ).
  * The derived classes each map intLogVerb to their backend log
  * parameter (e.g., LogToConsole for Gurobi, CPXPARAM_ScreenOutput for
  * CPLEX), which may clamp or otherwise alter the value; this member
  * preserves the original integer the caller asked for, so that base
  * methods (in particular compute() with its intRelaxIntVars == 2 loop)
  * can take it as the verbosity intended for SMS++-side logging. */
 int log_verbosity = 0;

 /* if true, no more than one OneVarConstraint can be associated to a
 *  single variable. */
 bool single_bound = false;

 /* if true, the model should be cleared and re-loaded. This parameter
  * can be useful when some Modifications are issued but they are not
  * handled by the specialized *MILPSolver. In this case, the model
  * should be reconstructed from scratch. */
 bool f_reset = false;

 /// the value of intConsModification, which nothing reads
 bool cons_modification = true;

 /// the value of intThrowReducedCostException
 bool throw_reduced_cost_exception;

 /** The value the dual objective takes along the unbounded dual direction
  * the last call to get_dual_direction() wrote in the Block, in the sign
  * convention of the dual solution this Solver produces. A derived class
  * whose back-end computes it records it there; NaN means that no direction
  * has been produced since the last compute(), or that the back-end does not
  * hand the value over, which is what has_dual_direction_value() reports. */
 OFValue f_dual_direction_value = std::numeric_limits< OFValue >::quiet_NaN();

 /** An array of length at least numcols containing pointers to character
  * strings containing the names of the variables. */
 std::vector< char * > colname;

 /** An array of length at least numrows containing pointers to character
  * strings containing the names of the constraints. */
 std::vector< char * > rowname;

 int sol_status = kUnEval; ///< Solution status (OK, Infeasible, ...)

 /// the iterations of the back-end in the current compute()
 /** Cleared by compute() before the first solve, and increased by each
  * guts_of_compute() of a derived class that counts the iterations of its
  * back-end [see get_elapsed_iterations()]. */
 long elapsed_iter = 0;

 /// whether the callback of the cutoffs has interrupted the current solve
 /** Set by the callback of a derived class (possibly from several threads
  * of the back-end) when the incumbent or the bound of the search reaches
  * dblUpCutOff or dblLwCutOff and it asks the back-end to stop; compute()
  * clears it before the solve and reads it after, giving kCutOff rather
  * than the error status of an interrupted run. */
 std::atomic< bool > f_cutoff_stop = false;

 /// the state given to eProgress [see get_progress()]
 Progress f_progress{ 0 , 0 , -1 , 0 };

 /// the start of the current compute(), for Progress::time
 std::chrono::steady_clock::time_point f_progress_start;

 /// the start of the current compute(), for dblMaxTime [see time_left()]
 std::chrono::steady_clock::time_point f_compute_start;

 /// whether compute() keeps the start of the previous one
 /** Set by a derived class between the calls to compute() that make up
  * one of its own, as MILPRelaxationSolver does around its feasibility
  * pump [see MILPRelaxationSolver::pump()], so that the solves of all of
  * them are given what is left of the same dblMaxTime [see time_left()];
  * the derived class clears it when its compute() ends. */
 bool f_keep_start = false;

 /// the seconds of the time limit that time_left() keeps aside
 /** Nonzero only while a derived class runs solves that must leave time to
  * a later one, as the feasibility pump of MILPRelaxationSolver leaves it
  * to the solve of the relaxation after it [see time_left()]. */
 double f_time_reserve = 0;

 /// serializes the calls of progress() from the threads of the back-end
 std::mutex f_progress_mutex;

 /// the seconds of each phase [see get_phase_time()]
 std::array< double , e_last_phase > f_phase_time{};

 /// how many PhaseTimer are timing each phase [see PhaseTimer]
 std::array< int , e_last_phase > f_phase_depth{};

 int int_vars{};           ///< Number of integer variables
 int static_vars{};        ///< Number of static variables
 int static_cons{};        ///< Number of static constraints
 int static_quadcons{};    ///< Number of static quadratic constraints
 int f_rsv_cols{};         ///< Reserved columns [see reserved_slots()]
 int f_rsv_rows{};         ///< Reserved rows [see reserved_slots()]
 int f_fake_cols{};        ///< Fake dynamic columns [see add_fake_cols()]
 int f_fake_rows{};        ///< Fake dynamic rows [see add_fake_rows()]

 /// the values of strWarmStartVariables and strWarmStartSolution
 /**< Kept only so that get_str_par() gives back what set_par() was given:
  * no :MILPSolver reads them. */

 std::string warmstart_variables; // warm start variables filename
 std::string warmstart_solution;  // warm start solution filename

 //std::vector< std::vector< AbstractPath >> v_warmstart_vars;
                                  // warm start variables
 //std::vector< Solution * > v_warmstart_sol;
                                  // warm start solutions

 //std::vector< int > v_warmstart_sol2vars;
                                  // corresponding variables for each solution

/** @} ---------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Get variable bounds for the problem
  *
  * The following two methods retrieve the upper and lower bound for the
  * given variable considering both the Variable bounds and all the active
  * OneVarConstraints active for that Variable that are not relaxed (a
  * relaxed one counts as - Inf and + Inf) and are of a Block of the
  * problem [see cast_bound()], intersected with the bounds that the solver
  * has and the Block has not [see write_col_bounds()].
  * @{ */

 /// gets the LB for the given variable in the problem
 virtual double get_problem_lb( const ColVariable & var ) const;

 /// gets the UB for the given variable in the problem
 virtual double get_problem_ub( const ColVariable & var ) const;

 /// gets both bounds for the given variable in the problem
 /// checks the optimality conditions of the solution [see dblKKTTol]
 /** Writes the solution in the Block, measures the residuals in
  * #kkt_residuals and returns the largest of them; with intSafeBound, it
  * also computes #f_safe_bound out of the same duals. */

 double check_kkt( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the columns and the rows of the problem loaded, in its order

 void problem_columns_rows( std::vector< ColVariable * > & cols ,
                            std::vector< FRowConstraint * > & rows ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the bound \p bound of a back-end, or the safe bound in its place
 /** Returns #f_safe_bound if it is finite and it is a bound on the side
  * of \p bound, i.e., \p lower is true (\p bound is the get_lb() of the
  * back-end) and the problem is a minimization, or \p lower is false and
  * it is a maximization; \p bound otherwise [see intSafeBound]. */

 [[nodiscard]] OFValue safe_bound_or( OFValue bound , bool lower ) const {
  return( std::isfinite( f_safe_bound ) && ( lower == ( objsense >= 0 ) ) ?
	  OFValue( f_safe_bound ) : bound );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 virtual std::array< double , 2 > get_problem_bounds(
					     const ColVariable & var ) const;

 /// the bounds of \p var in the Block: those of its type and of all its
 /// OneVarConstraint that are not relaxed and are of a Block of the problem
 /// [see cast_bound()], without those in the solver only
 std::array< double , 2 > block_bounds( const ColVariable & var ) const;

 /// block_bounds() out of the OneVarConstraint \p bounds of \p var
 std::array< double , 2 > block_bounds( const ColVariable & var ,
		    const std::vector< OneVarConstraint * > & bounds ) const;

 /// restricts \p bd to the bounds of \p var in the solver only
 void solver_bounds( const ColVariable & var ,
		     std::array< double , 2 > & bd ) const;

 /// writes in \p st the bounds in the solver only [see write_col_bounds()]
 void get_col_bounds( MILPSolverState & st ) const;

 /// replaces the bounds in the solver only with those of \p st
 void put_col_bounds( const MILPSolverState & st );

 /// restricts the bounds \p bd of the column of \p var to its value if fixed
 static void fix_bounds( const ColVariable & var ,
			 std::array< double , 2 > & bd ) {
  if( var.is_fixed() ) {
   bd[ 0 ] = std::max( bd[ 0 ] , double( var.get_value() ) );
   bd[ 1 ] = std::min( bd[ 1 ] , double( var.get_value() ) );
   }
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
 /// returns true if b belongs to the Block subtree loaded in this Solver

 bool is_mine( Block * b ) const {
  return( b && ( BFS_set.count( b ) > 0 ) );
  }

 /// \p i as a OneVarConstraint of a Block of the problem, nullptr otherwise
 /** A OneVarConstraint on a column that is of a Block out of #BFS_set (an
  * excluded sub-Block, or a Block out of the tree of the one of the
  * Solver) is not a bound of the problem, as a row of such a Block is not
  * a row of it [see Block.h]: it does not enter the bounds of the column,
  * a change of it reaches no Solver of the Block or is dropped, and its
  * dual is not written [see get_active_bounds()]. */

 OneVarConstraint * cast_bound( ThinVarDepInterface * i ) const {
  auto box = cast_active< OneVarConstraint >( i );
  return( box && is_mine( box->get_Block() ) ? box : nullptr );
  }

/*--------------------------------------------------------------------------*/
 /// true if \p n threads, the calling one comprised, can live together
 /** Creates the \p n - 1 threads other than the calling one, each taking
  * the memory of its own that a thread takes when it first allocates (the
  * arena of the allocator of the C library), holds them all until the last
  * is created and joins them: it is false if one could not be created, the
  * process or its user being at its limit of threads or of address space.
  * Once \p n threads have failed so, \p n or more are false with no thread
  * created for the rest of the process, since a back-end asks at every
  * solve, and creating and joining them each time can take most of the
  * time of the run. A back-end whose pool of threads fails when it cannot
  * create one, either
  * with an exception from a thread of its own or by ending the process, is
  * asked to run on one thread when this is false, before its pool is
  * started [see HiGHSMILPSolver::run_highs() and
  * MOSEKMILPSolver::guts_of_compute()]. */

 static bool can_create_threads( int n );

/*--------------------------------------------------------------------------*/
 /// gets the active constraints for the specified variable
 /** The constraints are written in \p active_constraints, which is cleared
  * first, so that a caller scanning many variables keeps one buffer. */
 void get_active_constraints( const ColVariable & var ,
               std::vector< FRowConstraint * > & active_constraints ) const;

 /// the dynamic_cast of \p i to T *, made once per dynamic type
 /** The active stuff of a ColVariable is taken to an FRowConstraint or to
  * a OneVarConstraint for each ColVariable that is loaded, which a large
  * problem does tens of millions of times [see memo_cast() in
  * SMSTypedefs.h]. */
 template< class T >
 static T * cast_active( ThinVarDepInterface * i ) {
  return( memo_cast< T * >( i ) );
  }

 /// gets the active bounds for the specified variable
 /** As get_active_constraints(), the bounds go in \p active_bounds. They are
  * found among the active stuff of the variable, those of a Block of the
  * problem only [see cast_bound()], which is what svar_to_bound and
  * dvar_to_bound keep track of. */
 void get_active_bounds( const ColVariable & var ,
		 std::vector< OneVarConstraint * > & active_bounds ) const;

 /// gets the bounds of a column, from svar_to_bound and dvar_to_bound
 /** As get_active_bounds(), but in constant time: the bounds of the
  * column \p col, whose ColVariable is \p var, go in \p bounds. */
 void get_column_bounds( int col , const ColVariable & var ,
                         std::vector< OneVarConstraint * > & bounds ) const;

 /// records the bounds of a column found by get_active_bounds()
 /** Writes the first of \p bounds in \p slot and the others in
  * m_more_bounds, for the ColVariable \p var. */
 void set_column_bounds( OneVarConstraint * & slot , const ColVariable & var ,
                         const std::vector< OneVarConstraint * > & bounds );

 /// the slot of the bounds of the column of \p var, or nullptr if none
 OneVarConstraint * * column_bound_slot( const ColVariable * var );

 /// records a bound added after the load among those of its column
 /** What set_column_bounds() does at the load, for the OneVarConstraint
  * \p con of a BlockModAdd: it goes in the slot of the column of its
  * ColVariable if this is empty, in m_more_bounds otherwise. It is done by
  * dynamic_modification() before add_dynamic_bound(), whatever the
  * back-end keeps of the problem, so that write_dual_solution() gives the
  * reduced cost of the column to every bound it has. */
 void add_column_bound( const OneVarConstraint * con );

 /// takes a bound removed after the load out of those of its column
 /** The converse of add_column_bound(), done by dynamic_modification()
  * before remove_dynamic_bound(): the OneVarConstraint \p con belongs to
  * its BlockModRmv and dies with it, hence it must not stay where
  * write_dual_solution() would write its dual. */
 void remove_column_bound( const OneVarConstraint * con );

/*--------------------------------------------------------------------------*/
/*----------------- INTERFACE FOR SUPPORTING MODIFICATIONS ---------------- */
/*--------------------------------------------------------------------------*/
/** @name Methods for modifying the constructed problem
 *
 * This is the API for supporting Modifications.
 * The method process_modifications() is the one that checks the Modification
 * queue for pending modifications and calls the proper method.
 * A derived class that wants to support modifications should implement the
 * virtual methods of this group.
 * @{ */

 /// processes all the pending modifications
 void process_modifications( void );

 /// whether \p mod has the terms in Variable that are not columns changed
 /** True if \p mod, or a Modification inside it if it is a
  * GroupModification, is about a row or an Objective with terms in Variable
  * that are not columns of the problem [see #f_out_fun], adds to a row or
  * to the Objective a Variable of a Block out of #BFS_set, or adds or
  * removes rows having one: the problem is then loaded again, since the
  * back-ends write such changes from the Block, which knows nothing of the
  * shifted sides. */
 [[nodiscard]] bool outside_terms_change( const Modification * mod ) const;

 /// whether a Variable that is not a column has changed value since loaded
 [[nodiscard]] bool outside_changed( void ) const;

 /// whether \p mod changes nothing but sides of rows and bounds of columns
 /** True if what \p mod says it changes [see Modification::changes()], or
  * each Modification of it if it is a GroupModification, is at most the
  * data of the Variable (their bounds, sign or fixing) and the sides of the
  * Constraint (relaxing or enforcing them included) [see intCertifyBasis];
  * a physical Modification that says nothing of the model is not read by
  * this Solver, and passes. */
 static bool bounds_only( const Modification * mod );

 /// whether \p mod changes nothing but the Objective and restrictions
 /** True if what \p mod says it changes [see Modification::changes()], or
  * each Modification of it if it is a GroupModification, does not make the
  * feasible region grow, does not change the coefficients of a Constraint
  * nor the integrality of a Variable, and adds or removes no Variable: the
  * Objective may change in any way, a bound or a side be tightened, a
  * Variable be fixed, a Constraint be enforced or added [see
  * intReoptimize]; a physical Modification that says nothing of the model
  * is not read by this Solver, and passes. */
 static bool restricts_only( const Modification * mod );

 /// whether the back-end keeps a search that only restrictions preserve
 /** If this returns true, the back-end keeps across compute() something
  * that holds as long as the Modification only change the Objective and
  * restrict the feasible region [see restricts_only() and intReoptimize],
  * e.g., the search tree of a MIP: process_modifications() then loads the
  * problem again whole at the first Modification that is not
  * restricts_only(), before the back-end sees it, as for an
  * NBModification, so that the handlers of the back-end only get the ones
  * it can apply to what it keeps. */

 [[nodiscard]] virtual bool keeps_search( void ) const { return( false ); }

 /// whether a pending Modification makes the problem be loaded again whole
 /** If this returns true, process_modifications() does not change the
  * problem of the back-end Modification by Modification: as soon as one is
  * pending, the whole problem is loaded again from the Block, as for an
  * NBModification. This is for a back-end that is not reliable on a problem
  * changed in place with the algorithm it has been asked to use. */

 virtual bool reload_on_modification( void ) { return( false ); }

 /// whether the data of a problem loaded again whole change in place
 /** Only asked if reload_on_modification() returns true. If this returns
  * true as well, a Modification that only changes data of the problem,
  * i.e., the linear part or the constant of the Objective through a
  * C05FunctionModLin or a shift, the bounds of a column, the sides of a
  * linear row or the sense of the Objective, is applied in place to
  * objective, lb, ub, rhs, rngval, sense and objsense, and f_changed says
  * which of them have changed [see modification_in_place()]; any other one
  * has the problem loaded again whole. */

 virtual bool updates_in_place( void ) const { return( false ); }

 /// whether the structure of a problem loaded again whole changes in place
 /** Only asked if reload_on_modification() and updates_in_place() return
  * true. If this returns true as well, the rows and the columns added or
  * removed, the coefficients added to a linear row or changed in it and
  * the Variable added to the Objective are applied in place to the arrays
  * of the problem (the matrix matbeg, matcnt, matind and matval included),
  * Modification by Modification as for a back-end that changes its own
  * model [see guts_of_process_modifications()], and f_changed has kRows,
  * kCols and kQuad for them; the data still change as for
  * updates_in_place(), and anything that cannot be applied in place has the
  * problem loaded again whole, as without this. The back-end then rebuilds
  * its data from the arrays of MILPSolver, and moves its last solution to
  * the new numbering by previous_column_index() and previous_row_index(),
  * which it has made the identity by consumed_changes() when it last read
  * the arrays. */

 virtual bool updates_structure_in_place( void ) const { return( false ); }

 /// the kinds of data that a Modification changes in place
 enum changed_data {
  kObj = 1 ,     ///< the linear part of the Objective
  kBounds = 2 ,  ///< the bounds of the columns
  kSides = 4 ,   ///< the sides of the rows
  kSense = 8 ,   ///< the sense of the Objective
  kRows = 16 ,   ///< rows added or removed, or coefficients of rows
  kCols = 32 ,   ///< columns added or removed
  kQuad = 64 ,   ///< the diagonal of the quadratic part of the Objective
  kAll = 127     ///< all of them, as after load_problem()
  };

 /// the data changed in place since the back-end has last read them
 /** A bitwise OR of changed_data: load_problem() sets it to kAll, each
  * Modification applied in place [see updates_in_place() and
  * updates_structure_in_place()] adds its kind, and the back-end clears it
  * once it has given the changes to its solver, by consumed_changes() if it
  * changes the structure in place. */

 unsigned int f_changed = 0;

 /// the back-end has read the arrays: f_changed is cleared, and the
 /// numbering of now is the one previous_column_index() maps to
 /** Called by a back-end that changes the structure in place [see
  * updates_structure_in_place()] once it has read the arrays, at the end
  * of its load_problem() and of each update of its data: f_changed is
  * cleared, and previous_column_index() and previous_row_index() become
  * the identity on the current columns and rows, the rows and the columns
  * added or removed from then on being composed with them.
  *
  * A back-end that does not change the structure in place only sets
  * f_changed to 0, and must not call this: every change of the structure
  * has the problem loaded again, so the maps that load_problem() writes
  * are already those to the problem it has last read, and it reads them
  * after it has cleared f_changed (to move its last solution to the new
  * numbering), which this would make the identity. */

 void consumed_changes( void );

 /// applies \p mod in place, if it can be
 /** Returns true if \p mod changes nothing in the problem (e.g., it comes
  * from an excluded sub-Block, it is about an excluded Objective, it is a
  * PolyhedralFunctionMod or a kind of Modification that MILPSolver does not
  * act upon), or if updates_in_place() is true and \p mod only changes data
  * of the problem, which are then changed in place and added to
  * f_changed; returns false if the problem has to be loaded again whole.
  * A GroupModification is so if all its sub-Modification are. */

 bool modification_in_place( const Modification * mod );

 /// whether the back-end changes the sides of a nonlinear row in place
 /** A change of the Function of a row that is not a LinearFunction makes
  * the problem be loaded again whole by every back-end, and so does a change
  * of the sides of such a row (or its relaxation) unless this returns true,
  * i.e., unless the back-end keeps the sides of these rows as those of the
  * linear ones. */

 virtual bool nonlinear_row_sides_in_place( void ) const
 {
  return( false );
  }

 /// whether the back-end takes quadratic rows
 /** A back-end that takes the rows whose Function is a DQuadFunction or a
  * QuadFunction [see is_quad_function()] adds and removes them in place:
  * these rows, and the rows and columns added or removed while there are
  * some, go to add_dynamic_constraints(), remove_dynamic_constraints(),
  * add_dynamic_variables() and remove_dynamic_variables(), and numquadrows
  * counts the quadratic rows added and removed, before the call for the
  * added ones and after it for the removed ones. One that does not, as
  * here, refuses a problem with quadratic rows at the load, and refuses it
  * with std::invalid_argument and the same message [see refuse() and
  * quad_rows_refusal()] when one is added, the next compute() loading the
  * problem again and refusing it until the row is removed. */

 virtual bool takes_quad_rows( void ) const { return( false ); }

 /// why a back-end that does not take quadratic rows refuses them
 /** The message of the refusal by load_problem(), and of the exception
  * thrown when a quadratic row is added [see takes_quad_rows()]. */

 [[nodiscard]] virtual std::string quad_rows_refusal( void ) const {
  return( classname() + "::load_problem: quadratic constraints are not "
          "supported" );
  }

 /// whether \p f makes a quadratic row, i.e., is a (D)QuadFunction
 /** These are the rows counted in numquadrows, also when their quadratic
  * part is empty. */

 static bool is_quad_function( const Function * f );

 /// the data of the quadratic row \p con in the indices of the problem
 /** For the row \f$ q x + x^\top Q x \f$ of \p con, whose Function is a
  * DQuadFunction or a QuadFunction: \p lind and \p lval get the nonzero
  * entries of \f$ q \f$, \p q the nonzero entries \f$ Q_{jk} \f$, keyed
  * by \f$ ( j , k ) \f$, both \f$ ( j , k ) \f$ and \f$ ( k , j ) \f$ of
  * an off-diagonal one being there as the QuadFunction has them. A
  * Variable that is not a column of the problem has no place in a
  * quadratic row, which then is refused [see refuse()]. */

 void read_quad_row( const FRowConstraint & con , std::vector< int > & lind ,
                     std::vector< double > & lval ,
                     std::map< mat_indices , double > & q );

 /// process all not-GroupModification (bulk of the work)
 void guts_of_process_modifications( const p_Mod mod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// executes a GroupModification whole, if the back-end knows how to
 /** A GroupModification is a bunch of Modification that the :Block has
  * declared to belong together, and some of these bunches are one single
  * operation of the underlying solver rather than many: the obvious case is
  * a whole column, which the "abstract" representation describes as one new
  * Variable plus one coefficient change for each row the Variable appears
  * in [see VariableGroupMod in Modification.h]. This method is asked whether
  * \p gmod is one of those before the group is taken apart: if it answers
  * true the group has been dealt with and nothing else is done with it, if
  * it answers false the sub-Modification are dispatched one by one exactly
  * as they are when they arrive alone.
  *
  * The implementation here recognises the shapes that the core describes and
  * hands each of them to a method of its own [see add_columns(),
  * remove_columns(), change_coefficients() and change_bounds()], which is
  * what a :MILPSolver overrides to turn the operation into one call of its
  * own API. Since those answer false unless
  * overridden, a back-end that does nothing keeps exactly the behaviour it
  * has today.
  *
  * @param gmod the GroupModification to be executed whole
  * @return true if the group has been executed, false to take it apart */

 virtual bool process_group_modification( const GroupModification * gmod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// collects a change of a datum in the batch of its kind
 /** A C05FunctionModLin, a OneVarConstraintMod, a VariableMod or a
  * RowConstraintMod is added to the batch of its kind, to be executed by
  * flush_batch() with the others in one operation of the back-end [see
  * change_coefficients()], and a PolyhedralFunctionMod is dropped; the
  * answer is false for anything else, which closes the batch. */
 bool batch_leaf( const Modification * mod );

 /// executes the batches collected by batch_leaf()
 void flush_batch( void );

 /// collects the rows of a BlockModAdd< FRowConstraint >
 /** The linear rows added by \p mod, but those of the cut pool, are added
  * to the batch of the rows, to be given to the back-end together with
  * those of the BlockModAdd that follow it [see flush_rows()]; the batch of
  * the data is executed first. The answer is false if \p mod is not such a
  * Modification, or if it is to be dealt with on its own because the
  * problem has or gets a row that is not linear. */
 bool batch_rows( const Modification * mod );

 /// adds the rows collected by batch_rows() in one operation
 void flush_rows( void );

 /// collects the rows of a BlockModRmv< FRowConstraint >
 /** The rows removed by \p mod, but those of the cut pool, are added to the
  * batch of the removed rows, to be taken away from the back-end together
  * with those of the BlockModRmv that follow it [see flush_removals()], as
  * the cuts that a bundle method drops one at a time come; the other
  * batches are executed first, and executing any of them executes this one
  * first, so that it never coexists with them. The answer is false if
  * \p mod is not such a Modification. */
 bool batch_removals( const Modification * mod );

 /// removes the rows collected by batch_removals() in one operation
 void flush_removals( void );

 /// collects a group that adds whole columns
 /** A GroupModification that adds whole columns [see column_group()] is
  * added to the batch of the columns, to be given to the back-end together
  * with those of the groups that follow it [see flush_columns()], as the
  * dual cuts of a decomposition, one column each, come; the batches of
  * the data and of the rows are executed first. The answer is false if
  * \p mod is not such a group. */
 bool batch_columns( const Modification * mod );

 /// adds the columns collected by batch_columns() in one operation
 /** If add_columns() does not take them together, each group goes on its
  * own, as it does when it comes alone. */
 void flush_columns( void );

 /// the group \p gmod as a VariableGroupMod of whole columns, or nullptr
 /** \p gmod is executed whole by add_columns() or remove_columns() only if
  * it declares the column shape and holds nothing but the Variable coming
  * or going and the coefficients that go with them, none of an excluded
  * sub-Block. */
 const VariableGroupMod * column_group( const GroupModification * gmod )
  const;

 /// executes the batch of the bounds only [see batch_leaf()]
 void flush_bounds( void );

 /// executes the batch of the Variable only [see batch_leaf()]
 void flush_variables( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// adds the whole column of each of the given Variable in one operation
 /** Called when the VariableGroupMod \p gmods, one after the other in the
  * queue, say that \p vars, theirs in the same order, have been added to
  * the Block, with all the coefficient changes that the addition has
  * caused inside each group [see process_group_modification() and
  * batch_columns()]. The Variable are in the Block already, hence each of
  * them knows the Function it is active in and each Function knows its
  * coefficient: the column is therefore available without reading the
  * sub-Modification at all.
  *
  * The implementation here adds the columns to the arrays when the matrix
  * is kept up to date [see structure_tracked()], for a back-end that
  * reloads in place [see updates_structure_in_place()] or for MILPSolver
  * used alone, their entries waiting for the end of the queue [see
  * apply_pending_structure()]; otherwise it does nothing and answers false,
  * which is how a back-end says that the columns have to be built one
  * group, and then one Modification, at a time as usual.
  *
  * @param vars the Variable whose columns are being added
  * @param gmods the groups that add them
  * @return true if the columns have been added */

 virtual bool add_columns( const std::vector< Variable * > & vars ,
                 const std::vector< const GroupModification * > & gmods );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// reads the entries of a group that declares a column
 /** Reads what the groups \p gmods of the column shape hold, \p vars being
  * their Variable in the same order, without touching the model, so that
  * a group which turns out not to be a plain column can still be handed
  * back to the one-by-one path: the entries of the new columns come back
  * as the three parallel vectors \p econs (the row an entry belongs to),
  * \p evars (which of \p vars the entry belongs to) and \p evals (its
  * value), and the cost of each of \p vars, summed over the Objective it
  * appears in, comes back in \p cost. If \p qcost is given, a
  * DQuadFunction in the Objective is read as well, the linear part of the
  * cost going in \p cost and the quadratic one in \p qcost; otherwise it
  * is not a column, as any other Function that is not linear.
  *
  * Returns false, leaving the four untouched, if a group is not a plain
  * addition of whole columns: something other than a linear Function, a
  * removal inside an addition, or an entry of a Variable that was there
  * already, whose cost would have to be read back from the model; each
  * group is read on its own, so a Variable that another of \p gmods adds
  * is one of those.
  *
  * The entries are replayed from the group rather than read from the Block,
  * which by the time a Modification is processed has moved on: this is what
  * the handlers do one at a time [see constraint_fvars_modification() and
  * objective_fvars_modification()]. */

 bool read_column_group( const std::vector< Variable * > & vars ,
                 const std::vector< const GroupModification * > & gmods ,
                         std::vector< const FRowConstraint * > & econs ,
                         std::vector< Index > & evars ,
                         std::vector< double > & evals ,
                         std::vector< double > & cost ,
                         std::vector< double > * qcost = nullptr );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// removes the whole column of each of the given Variable in one operation
 /** The counterpart of add_columns(): \p vars are being removed from the
  * Block, and with them every coefficient they have in any row, which is
  * what deleting the column does by itself. Note that the Variable are
  * still in the data structures of the :MILPSolver when this is called, and
  * they are still those of the model, so their indices are the right ones.
  *
  * The implementation here removes the columns from the arrays when the
  * matrix is kept up to date [see structure_tracked()], for a back-end that
  * reloads in place [see updates_structure_in_place()] or for MILPSolver
  * used alone, the coefficients going with the columns; otherwise it does
  * nothing and answers false, which is how a back-end says that the column
  * has to be emptied one Modification at a time as usual.
  *
  * @param vars the Variable whose columns are being removed
  * @return true if the columns have been removed */

 virtual bool remove_columns( const std::vector< Variable * > & vars ,
                              const GroupModification * gmod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the linear coefficients of \p mods in one operation
 /** Called when a group contains nothing but changes of the linear
  * coefficients of some Function, which is what a :Block issues when one
  * datum of it enters many rows, or many entries of the same row: each of
  * them is a Modification of its own, and the model has to be told all of
  * them, but it can be told once [see process_group_modification()].
  *
  * The implementation here does nothing and answers false, which is how a
  * back-end says that the changes have to be made one at a time as usual.
  *
  * @param mods the changes, in the order they were issued
  * @return true if the changes have been made */

 virtual bool change_coefficients(
                     const std::vector< const FunctionMod * > & mods ) {
  return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the bounds of \p mods in one operation
 /** The counterpart of change_coefficients() for the bounds: a group of
  * OneVarConstraintMod, which is what a :Block issues when it fixes or frees
  * a whole set of Variable at once.
  *
  * The implementation here does nothing and answers false, which is how a
  * back-end says that the bounds have to be written one at a time as usual.
  *
  * @param mods the changes, in the order they were issued
  * @return true if the bounds have been written */

 virtual bool change_bounds(
              const std::vector< const OneVarConstraintMod * > & mods ) {
  return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the state of a whole set of Variable in one operation
 /** Executes a batch of VariableMod, i.e., of changes of the state of a
  * Variable, all of which the Solver has collected out of one
  * GroupModification [see process_group_modification()]; returns true if
  * it has done so, false if the batch has to be executed one Modification
  * at a time, which is what the implementation in the base class does.
  *
  * What a back-end can do in one operation here is the fixing and the
  * unfixing, which is a change of the bounds of the columns; a batch
  * carrying a change of integrality is refused, that one being a call per
  * column anyway. A column can be named several times in the same batch,
  * e.g., a Variable fixed and unfixed again, and what it has to end up with
  * is the state of the last of them, exactly as when the same changes are
  * executed one at a time.
  *
  * A batch of these and a batch of changes of the bounds [see
  * change_bounds()] are kept apart and executed in the order they were
  * issued, both being about the same attribute of the model. */

 virtual bool change_variables(
                        const std::vector< const VariableMod * > & mods ) {
  return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the sides of the rows of \p mods in one operation
 /** The counterpart of change_bounds() for the rows: a group of
  * RowConstraintMod, which is what a :Block issues when one datum of it is
  * the right-hand side of a whole vector of Constraint, one per time
  * instant.
  *
  * The implementation here does nothing and answers false, which is how a
  * back-end says that the sides have to be written one at a time as usual.
  *
  * @param mods the changes, in the order they were issued
  * @return true if the sides have been written */

 virtual bool change_sides(
              const std::vector< const RowConstraintMod * > & mods ) {
  return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// whether write_col_bounds() writes the bounds of a column in the solver
 /** The base class answers true for a back-end that loads the problem again
  * whole and changes its data in place [see reload_on_modification() and
  * updates_in_place()]; GRBMILPSolver, CPXMILPSolver, HiGHSMILPSolver and
  * SCIPMILPSolver answer true with their own calls. */

 virtual bool can_write_col_bounds( void ) {
  return( reload_on_modification() && updates_in_place() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes in the solver the bounds of the column of \p var
 /** Writes in the solver, and only there, the bounds that
  * get_problem_bounds() gives for \p var, i.e., those of the Block
  * intersected with the ones of #f_col_bounds, the value of \p var if it is
  * fixed; it is what the back-end does when it processes a
  * OneVarConstraintMod, with no Modification. Returns false, with nothing
  * done, if \p var has no column or the back-end cannot do it [see
  * can_write_col_bounds()]; the base class writes them in lb and ub, for
  * the next solve of a back-end that changes its data in place. */

 virtual bool write_col_bounds( const ColVariable & var );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// whether write_obj_coefs() writes the costs of the columns in the solver
 /** The base class answers false; GRBMILPSolver, CPXMILPSolver,
  * HiGHSMILPSolver and SCIPMILPSolver answer true, since they change the
  * linear coefficients of their Objective in place [see
  * set_linear_objective()]. */

 virtual bool can_write_obj_coefs( void ) { return( false ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes in the solver the costs \p obj of the columns
 /** Writes in the solver, and only there, the linear coefficients \p obj of
  * the Objective, one per column in the order of the columns, as
  * set_linear_objective() does, with no Modification; the next solve
  * starts from the last basis, if any, but certifies nothing with it [see
  * intCertifyBasis]. The vector objective is not changed, and the costs of
  * the Block come back by give_back_obj_coefs(). Until then compute()
  * leaves the Modification in the queue, since one that gives a difference
  * (say, a C05FunctionModLin of the Objective) would be added to the costs
  * in the solver, which are not those of the Block; it does no separation
  * [see intRelaxIntVars], and its check of the optimality conditions [see
  * dblKKTTol] is that of the primal residual only, the duals being those
  * of other costs. Returns false, with nothing done, if \p obj has not
  * numcols entries or the back-end cannot do it [see
  * can_write_obj_coefs()]. */

 virtual bool write_obj_coefs( const std::vector< double > & obj );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes in the solver the costs \p obj of the Block, after
 /// write_obj_coefs()
 /** Writes \p obj in the solver as write_obj_coefs() does, \p obj being
  * the costs of the Block when the costs of write_obj_coefs() have been
  * first written, and makes the next compute() process the Modification
  * that came since, which are thus applied to the costs of the Block.
  * Returns false, with nothing done, as write_obj_coefs() does. */

 bool give_back_obj_coefs( const std::vector< double > & obj );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// Checks if the given function is an objective function
 /** This method is meant to be used by process_modifications() when a
  * FunctionMod is catched, in order to discriminate between a modification
  * of the objective function and one of a constraint.
  * The method checks against the block's and all the sub-blocks' OFs.
  *
  * @param f a function
  * @return true if the function belongs to the objective, false otherwise
  */
 static bool is_of( Function * f );

 /// true if \p mod is, or has inside, a Modification of an ignored Objective
 /** Returns true if \p mod is an ObjectiveMod, a FunctionMod or a
  * FunctionModVars of the Objective of a Block given to
  * Solver::set_excluded_objectives(), or a GroupModification having one of
  * them inside at any depth. */
 [[nodiscard]] bool touches_excluded_objective( const Modification * mod )
  const;

 /// handles a variable modification
 virtual void var_modification( const VariableMod * mod );

 /// handles an objective modification
 virtual void objective_modification( const ObjectiveMod * mod );

 /// handles a constraint modification
 virtual void const_modification( const ConstraintMod * mod );

 /// handles a bound modification
 virtual void bound_modification( const OneVarConstraintMod * mod );

 /// handles the relaxation or the enforcement of the OneVarConstraint con
 /** A relaxed OneVarConstraint is not a bound of the problem: its column
  * has the bounds of its ColVariable intersected with those of the other
  * OneVarConstraint on it that are not relaxed [see block_bounds()], and
  * enforcing it again brings its sides back in. The ConstraintMod that
  * relaxes or enforces \p con is given to bound_modification() as the
  * change of both its sides, so that every back-end follows it. */

 void relaxed_bound_modification( OneVarConstraint * con );

 /// handles a function modification applied to the objective
 /** A column sums the coefficients of all the Objective it is in, hence a
  * C05FunctionModLin adds its differences, on a LinearFunction and on a
  * DQuadFunction alike, the quadratic coefficients of the latter being
  * apart from the linear ones, and a change of the constant
  * only adds its shift to the constant, while any other change, which
  * gives no difference, has the problem loaded again (f_reset). */
 virtual void objective_function_modification( const FunctionMod * mod );

 /// handles a function modification applied to a constraint
 virtual void constraint_function_modification( const FunctionMod * mod );

 /// handles a function vars modification to the objective
 /** The coefficients of the added Variable are added to their columns, as
  * in objective_function_modification(); a removal, whose coefficients are
  * no longer in the Function, has the problem loaded again (f_reset). */
 virtual void objective_fvars_modification( const FunctionModVars * mod );

 /// handles a function vars modification to a constraint
 virtual void constraint_fvars_modification( const FunctionModVars * mod );

 /// handles a dynamic modification
 virtual void dynamic_modification( const BlockModAD * mod );

 /// handles a change, a relaxation or an enforcement of a ConeConstraint
 /** The ConeConstraint is recorded in #f_cchg, whatever the Modification:
  * its data are read at the end of the queue [see flush_cones()]. */
 void cone_modification( const ConeConstraint * cone );

 /// throws if the back-end does not take the ConeConstraint \p c
 /** Throws std::invalid_argument, with \p where in the message, if the
  * dimension of \p c is not valid for its cone, if supports_cone() is
  * false, or if a Variable of \p c has a weight other than 1. */
 void check_cone( const ConeConstraint & c , const char * where ) const;

 /// whether \p mod adds or removes ConeConstraint
 [[nodiscard]] static bool is_cone_mod( const BlockModAD * mod );

 /// whether the problem has a ConeConstraint
 [[nodiscard]] bool has_cones( void ) const {
  return( m_cone_slot.size() + f_cadd.size() > 0 );
  }

 /// gives the ConeConstraint of the queue to the back-end
 /** Called at the end of the queue of the Modification, if the problem has
  * not been loaded again while processing it: the ConeConstraint added and
  * not removed take a slot and are passed to add_cones(), then those
  * changed, relaxed or enforced, that have a slot and were not just added,
  * are passed to change_cones(); then the structures of the queue are
  * emptied and the removed ConeConstraint are released. */
 void flush_cones( void );

 /// empties the structures of the queue and releases the removed cones
 void clear_cone_queue( void );

 /// loads the ConeConstraint in the slots \p slots
 /** The ConeConstraint in the slots of \p slots, in increasing order, are
  * new for the back-end, which loads them [see cone_map()], with the free
  * domain if they are relaxed. A slot may have been used by a removed
  * ConeConstraint [see release_cone()]. load_problem() fills the slots
  * [ 0 , v_cone.size() ) and calls no hook: the load_problem() of a
  * back-end that takes ConeConstraint gives them all to this method once
  * its own problem is loaded. The method of the base class throws
  * std::logic_error, since supports_cone() is false for any cone. */
 virtual void add_cones( const std::vector< int > & slots );

 /// loads again the data of the ConeConstraint in the slots \p slots
 /** The rows of F, g, the parameter of the cone and whether it is relaxed
  * may have changed. The method of the base class throws
  * std::logic_error. */
 virtual void change_cones( const std::vector< int > & slots );

 /// releases the slot \p slot of a removed ConeConstraint
 /** Called when the BlockModRmv is processed, before the slot is freed: the
  * back-end makes the conic constraint of the slot void (e.g., by giving
  * it the free domain), and may reuse it for the next ConeConstraint given
  * to add_cones() in the same slot. The ConeConstraint is still alive, but
  * its data are not to be read. The method of the base class throws
  * std::logic_error. */
 virtual void release_cone( int slot );

 /// the affine map of the ConeConstraint in the slot \p slot
 /** Writes the k rows of F in CSR form, row i being in [ beg[ i ] ,
  * beg[ i + 1 ] ) of \p ind (the columns) and \p val, the weights of the
  * Variable not being applied [see check_cone()], and g in \p g, always
  * of size k. Throws std::logic_error if a Variable has no column. */
 void cone_map( int slot , std::vector< int > & beg ,
                std::vector< int > & ind , std::vector< double > & val ,
                std::vector< double > & g ) const;

 /// the slot of the ConeConstraint \p c, or -1 if it has none
 [[nodiscard]] int cone_slot( const ConeConstraint * c ) const {
  auto it = m_cone_slot.find( c );
  return( it == m_cone_slot.end() ? -1 : it->second );
  }

 /// handles a change of the weights of a Block [see BlockWeightMod]
 /** The Objective of the problem, and its constant, are built again when
  * the weight of the Objective has changed [see set_linear_objective()], and
  * the coefficients of the Variable of the Block and of those below it in
  * the rows outside of it when the constraints weight has [see
  * set_matrix_coefficients()]; the diagonal of the quadratic part of the
  * Objective changes only in the columns of a Block below the changed one
  * whose quadratic coefficient is not 0 [see set_quadratic_objective()].
  * f_reset is set, so that the problem is loaded again whole, if a Block
  * below the changed one has off-diagonal quadratic terms, if a row whose
  * coefficients change is not linear, or if the back-end does not change
  * them in place. */
 void weight_modification( const BlockWeightMod * mod );

 /// gives the back-end the linear coefficients \p obj of the Objective
 /** \p obj has one coefficient per column, in the order of the columns,
  * the weights comprised, and 0 on the ones of the back-end [see
  * is_backend_col()], whose cost is the back-end's. The method of the base
  * class sets f_reset, so that the problem is loaded again: a back-end that
  * can change the coefficients of its Objective in place redefines it. */
 virtual void set_linear_objective( const std::vector< double > & obj ) {
  f_reset = true;
  }

 /// gives the back-end new diagonal coefficients of the quadratic Objective
 /** The coefficient of x_j^2, for j = cols[ i ], becomes vals[ i ], the
  * weights comprised, as in q_objective (with no factor 1/2). The method of
  * the base class sets f_reset, so that the problem is loaded again: a
  * back-end that can change them in place redefines it. */
 virtual void set_quadratic_objective( const std::vector< int > & cols ,
                                       const std::vector< double > & vals ) {
  f_reset = true;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// gives the back-end new coefficients of the matrix
 /** The coefficient of the column cols[ i ] in the linear row rows[ i ]
  * becomes vals[ i ], the weights comprised. The method of the base class
  * sets f_reset, so that the problem is loaded again: a back-end that can
  * change the coefficients in place redefines it. */
 virtual void set_matrix_coefficients(
	    const std::vector< const FRowConstraint * > & rows ,
	    const std::vector< int > & cols ,
	    const std::vector< double > & vals ) {
  f_reset = true;
  }

 /// computes the weights of the Block of v_BFS
 /** Fills f_obj_weight and f_cons_weighted out of the weights of the
  * Block of v_BFS [see objective_weight() and constraints_weight()]. */
 void refresh_weights( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// calls \p f on every addition of FRowConstraint inside \p mod
 /** The rows that a Block generates may well arrive inside a
  * GroupModification, which a scan of the first level alone does not see,
  * and the rows would then silently disappear: this walks the group,
  * however deep it is, and calls \p f on each BlockModAdd< FRowConstraint >
  * in the order they were issued [see perform_separation()]. */

 static void for_each_row_addition( const Modification * mod ,
  const std::function< void( const BlockModAdd< FRowConstraint > * ) > & f );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the rows that a callback gives the back-end at the current point
 /** To be called from within the callback of the back-end, with the Block
  * lock()-ed and the point (be it a relaxed or a feasible one) written in
  * its Variable. It calls generate_dynamic_constraints( cfg ) on the Block
  * and writes in \p rows, which is supposed to be empty, the rows that the
  * callback has to give the back-end at this point: (i) all the dynamic
  * FRowConstraint that the Block has added in the call, and (ii) for each
  * set of Variable on which none of (i) is written, the most violated row
  * of the pool written on that set, if any is violated.
  *
  * The pool is the set of the rows that the Block has added during the
  * callbacks of this Solver: they are dynamic Constraint of the Block, and
  * this Solver knows them, but they are not rows of the model. A row that
  * a callback gives a back-end as a user cut or a lazy constraint belongs
  * to that solve, and a back-end is free to discard it and to show the
  * same point again later (another thread, a cut not deemed useful): a
  * Block that does not give again a Constraint it already has is then
  * served by (ii). When the BlockModAdd of a row of the pool is processed,
  * the row is not added to the model; when its BlockModRmv is, the row
  * leaves the pool [see dynamic_modification()].
  *
  * Hence, with lazy constraint separation the model keeps the rows of the
  * formulation alone, and those separated are given back by the callback
  * whenever they are violated, solve after solve. If the next solve does
  * not separate lazy constraints [see cut_pool_enforced()], before it the
  * pool becomes rows of the model, as the BlockModAdd would have made it;
  * so does load_problem(), which reads all the dynamic Constraint of the
  * Block. */

 void separate_in_callback( Configuration * cfg ,
                            std::vector< const FRowConstraint * > & rows );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// whether the callback of the next solve gives back the pool
 /** True if the next solve will run the callback that separates lazy
  * constraints, which is what makes it safe to keep the pool out of the
  * model: the default says so for the MIP path, i.e., with integer columns
  * and intRelaxIntVars == 0, when intCutSepPar has bit 2 set; a back-end
  * that cannot give lazy constraints from its callback answers false. */

 virtual bool cut_pool_enforced( void ) const {
  return( ( CutSepPar & 4 ) && ( int_vars > 0 ) && ( ! relax_int_vars ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// whether the next solve may set check_tol
 /** True if guts_of_compute() may give a solution that it does not trust
  * and set check_tol for compute() to check it [see check_tol]: the check
  * writes the solution in the Block, which compute() then keeps lock()-ed
  * for the whole solve instead of read_lock()-ing it only for
  * process_modifications(). The default says false; a back-end that sets
  * check_tol answers for the model it has loaded. */

 virtual bool may_check_solution( void ) const { return( false ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// adds all the rows of the pool to the model, and empties it

 void flush_cut_pool( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// empties the pool without adding its rows to the model

 void clear_cut_pool( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// removes \p con from the pool, returning false if it is not there

 bool erase_from_cut_pool( const FRowConstraint * con );

 /// adds a single new dynamic constraint
 /** Notice that empty constraints, i.e., constraints with null function, are
  * by definition equals to zero, so as in some cases it might be useful to
  * handle them, if FRowConstraint::get_function() returns nullptr, then the
  * constraint will be added and the respective row will be generated since,
  * formally speaking, an empty constraint is linear since the identical
  * function zero is.
  *
  * @param con a reference to a FRowConstraint
  */
 virtual void add_dynamic_constraint( const FRowConstraint * con );

 /// batch-adds a sequence of new dynamic constraints
 /** Default implementation simply loops over \p cons calling
  * add_dynamic_constraint() once per row, which keeps every derived
  * :MILPSolver functionally correct. Derived classes whose back-end
  * exposes a multi-row insertion entry point (e.g. CPLEX
  * CPXaddrows( ..., nrows, ... ), Gurobi GRBaddconstrs, HiGHS
  * Highs_addRows) override this method to push the whole batch in a
  * single API call, which avoids the per-row overhead of repeatedly
  * touching the back-end's internal data structures when a
  * BlockModAdd<FRowConstraint> arrives with many rows at once (the
  * typical case for a PolyhedralFunctionModAddd retraduced by the
  * owning PolyhedralFunctionBlock into a single batched
  * add_dynamic_constraints(f_const, newc, ...)). The contract is the
  * same as add_dynamic_constraint() applied row-by-row: the order in
  * \p cons is preserved, every row gets the next free slot in numrows,
  * and the dictionaries (dcon_to_idx / idx_to_dcon) are updated
  * accordingly. */

 virtual void add_dynamic_constraints(
                       const std::vector< const FRowConstraint * > & cons ) {
  for( auto * con : cons )
   add_dynamic_constraint( con );
  }

 /// adds a single new dynamic variable
 virtual void add_dynamic_variable( const ColVariable * var );

 /// adds several dynamic variables at once
 /** The columns of a BlockModAdd< ColVariable > are handed over here in one
  * go, so that a back-end can add them with one call; the default adds them
  * one by one, and the result is the same as that of add_dynamic_variable()
  * applied to each, in the order of \p vars. */
 virtual void add_dynamic_variables(
                          const std::vector< const ColVariable * > & vars ) {
  for( auto * var : vars )
   add_dynamic_variable( var );
  }

 /// adds a single new dynamic bound
 /** The bounds of the column of the ColVariable of \p con are already
  * recorded when this is called [see add_column_bound()]: a back-end gives
  * the new bounds of the column to its solver, and need not call this,
  * which updates lb and ub when they are kept. */
 virtual void add_dynamic_bound( const OneVarConstraint * con );

 /// removes a single dynamic constraint
 virtual void remove_dynamic_constraint( const FRowConstraint * con );

 /// removes several dynamic constraints at once
 /** The rows of a BlockModRmv< FRowConstraint >, together with those of
  * the ones that follow it [see batch_removals()], are handed over here in
  * one go, so that a back-end that has to do something costly after a
  * deletion (as GUROBI, which has to update the model) does it once; the
  * default removes them one by one, and the result is the same as that of
  * remove_dynamic_constraint() applied to each, in any order. */
 virtual void remove_dynamic_constraints(
                       const std::vector< const FRowConstraint * > & cons ) {
  for( auto * con : cons )
   remove_dynamic_constraint( con );
  }

 /// removes a single dynamic variable
 virtual void remove_dynamic_variable( const ColVariable * var );

 /// removes several dynamic variables at once
 /** As remove_dynamic_constraints(), for the columns of a
  * BlockModRmv< ColVariable >. */
 virtual void remove_dynamic_variables(
                          const std::vector< const ColVariable * > & vars ) {
  for( auto * var : vars )
   remove_dynamic_variable( var );
  }

 /// removes a single dynamic bound
 /** As add_dynamic_bound(), \p con being already out of the bounds of its
  * column [see remove_column_bound()]. */
 virtual void remove_dynamic_bound( const OneVarConstraint * con );

/*--------------------------------------------------------------------------*/
 /// records dynamic rows added at the end, in the order given
 /** What MILPSolver::add_dynamic_constraint() does for one row, for all of
  * \p cons at once: the dictionaries are merged in one pass, so that adding
  * k rows to n costs O( n + k log k ) rather than O( k n ). A back-end adding
  * several rows calls this once instead of add_dynamic_constraint() for
  * each. */
 void register_dynamic_constraints(
                              std::span< const FRowConstraint * const > cons );

 /// records dynamic columns added at the end, in the order given
 /** As register_dynamic_constraints(), for the columns. */
 void register_dynamic_variables(
                                 std::span< const ColVariable * const > vars );

 /// forgets dynamic rows removed together
 /** What MILPSolver::remove_dynamic_constraint() does for one row, for all
  * of \p cons at once: the survivors are renumbered in one pass, so that
  * removing k rows of n costs O( n log k ) rather than O( k n ). The indices
  * of \p cons are those before the removal, in any order. */
 void forget_dynamic_constraints(
                              std::span< const FRowConstraint * const > cons );

 /// forgets dynamic columns removed together
 /** As forget_dynamic_constraints(), for the columns. */
 void forget_dynamic_variables(
                                 std::span< const ColVariable * const > vars );

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------- COLUMNS AND ROWS OF THE BACK-END ---------------------*/
/*--------------------------------------------------------------------------*/
/** @name Columns and rows of the back-end
 *
 * A :MILPSolver may need columns and rows of its own, which no Variable or
 * Constraint of the Block has, e.g., the epigraph \f$ \tau \f$ of a
 * quadratic Objective written as a cone, or the auxiliary column
 * \f$ v \f$ of a quadratic row \f$ q x + v \leq q_0 \f$,
 * \f$ v \geq x^\top Q x \f$. These are entries of the same numbering as
 * the dynamic ColVariable and FRowConstraint, with nullptr in idx_to_dvar
 * and idx_to_dcon: variable_with_index() and constraint_with_index() give
 * nullptr on them, index_of_variable() and index_of_constraint() never give
 * them, write_var_solution() and write_dual_solution() skip them, and the
 * base get_col_solution() gives 0 on them. Hence the index of the base is
 * the one of the back-end, and the vectors of the problem keep their length
 * numcols or numrows.
 *
 * MILPSolver writes inert data in them: a column fixed at \f$ [ 0 , 0 ] \f$,
 * continuous, with cost 0 and no entry; a row 'L' with rhs +Inf, i.e., always
 * satisfied, with no entry; a name "rsv_<k>" with intUseCustomNames for the
 * reserved ones. The class that asked for them gives them its own data, in
 * its own model or in the solver only [see write_reserved_coefs()].
 *
 * They are of two kinds. The reserved ones, asked by reserved_slots() at
 * the load, are a buffer numbered right after the static
 * columns (rows) and before the dynamic ones, i.e., they are static_vars,
 * ..., static_vars + n - 1 (static_cons, ..., for the rows): since only the
 * columns and rows after the static ones are ever removed, and the dynamic
 * ones all come after them, they keep their index for as long as the problem
 * stays loaded, and dynamic columns and rows are added and removed with no
 * index of the back-end to change. The fake dynamic ones, added after the
 * load by add_fake_cols() and add_fake_rows(), are numbered as dynamic
 * entries with no Variable or Constraint: they are appended at the end and
 * removed by remove_fake_cols() and remove_fake_rows(), the following
 * indices moving down as for the removal of dynamic ones, at the same
 * cost.
 *
 * Any class of the hierarchy may reserve columns and rows, e.g., the
 * feasibility pump of MILPRelaxationSolver or the epigraph of a back-end.
 * The reserved block grows along the hierarchy as the parameters do [see
 * int_par_type_MILP]: each class that wants some takes its own range after
 * those of its base classes, and knows nothing of those of its derived
 * ones [see reserved_slots()].
 * @{ */

 /// the columns and rows reserved at load_problem()
 /** Called by load_problem() once the Block has been counted (so v_cone,
  * numquadrows, static_vars and static_cons are known) and before any index
  * is given, with the Block read-locked; it returns how many columns and
  * rows are reserved between the static and the dynamic ones. A derived
  * class that wants some calls the reserved_slots() of its base class,
  * whose ( c , r ) are those of the classes above it, records them as the
  * start of its own range (its columns being first_reserved_col() + c ,
  * ..., and its rows first_reserved_row() + r , ...), and returns them plus
  * its own; a class derived from it then does the same, after them. The
  * count holds for one loaded problem. The base class reserves none. */

 virtual std::pair< int , int > reserved_slots( void ) {
  return( std::make_pair( 0 , 0 ) );
  }

 /// the index of the first column reserved at load_problem()
 [[nodiscard]] int first_reserved_col( void ) const {
  return( static_vars );
  }

 /// the index of the first row reserved at load_problem()
 [[nodiscard]] int first_reserved_row( void ) const {
  return( static_cons );
  }

 /// whether column \p j is reserved at the load, by any class
 [[nodiscard]] bool is_reserved_col( int j ) const {
  return( is_reserved_col( j , 0 , f_rsv_cols ) );
  }

 /// whether row \p i is reserved at the load, by any class
 [[nodiscard]] bool is_reserved_row( int i ) const {
  return( is_reserved_row( i , 0 , f_rsv_rows ) );
  }

 /// whether column \p j is one of the \p n reserved ones from
 /// first_reserved_col() + \p c, the range of a class [see reserved_slots()]
 [[nodiscard]] bool is_reserved_col( int j , int c , int n ) const {
  return( ( j >= static_vars + c ) && ( j < static_vars + c + n ) &&
	  ( c + n <= f_rsv_cols ) );
  }

 /// whether row \p i is one of the \p n reserved ones from
 /// first_reserved_row() + \p r, the range of a class [see reserved_slots()]
 [[nodiscard]] bool is_reserved_row( int i , int r , int n ) const {
  return( ( i >= static_cons + r ) && ( i < static_cons + r + n ) &&
	  ( r + n <= f_rsv_rows ) );
  }

 /// whether the back-end writes the data of the reserved columns and rows
 /** True if write_reserved_coefs(), write_reserved_rhs() and
  * write_reserved_col_bounds() change the solver in place now. The base
  * class answers false; GRBMILPSolver, CPXMILPSolver and SCIPMILPSolver
  * answer true, and HiGHSMILPSolver unless its interior point may run [see
  * HiGHSMILPSolver::bind_free_rows()]. */

 virtual bool can_write_reserved_slots( void ) { return( false ); }

 /// writes the entries of reserved rows in the solver only
 /** The coefficient of column cols[ k ] in the reserved row rows[ k ]
  * becomes vals[ k ], 0 taking the entry away; a column may be one of the
  * Block or a reserved one. Each class writes in its own range only [see
  * reserved_slots()]. Nothing is written in the vectors of the problem,
  * which keep the inert data, nor in the Block; the next solve starts from
  * the last basis, if any, and certifies nothing with it [see
  * intCertifyBasis]. Returns false, with nothing done, if an index is not
  * of a reserved row or of a column, or if the three vectors have not the
  * same size; throws std::logic_error if the back-end cannot do it. */

 bool write_reserved_coefs( const std::vector< int > & rows ,
			    const std::vector< int > & cols ,
			    const std::vector< double > & vals );

 /// writes the right-hand sides of reserved rows in the solver only
 /** A reserved row is always \f$ a^\top x \leq b \f$: rows[ k ] gets
  * \f$ b = \f$ rhs[ k ], +Inf making it free. Otherwise as
  * write_reserved_coefs(). */

 bool write_reserved_rhs( const std::vector< int > & rows ,
			  const std::vector< double > & rhs );

 /// writes the bounds of reserved columns in the solver only
 /** The reserved column cols[ k ] gets the bounds lb[ k ] and ub[ k ]; its
  * type is always continuous. Otherwise as write_reserved_coefs(). */

 bool write_reserved_col_bounds( const std::vector< int > & cols ,
				 const std::vector< double > & lb ,
				 const std::vector< double > & ub );

 /// the back-end part of write_reserved_coefs(), whose arguments it has
 /// checked
 /** The base class throws std::logic_error: a back-end that answers true
  * to can_write_reserved_slots() redefines it, and the two below. */

 virtual void set_reserved_coefs( const std::vector< int > & rows ,
				  const std::vector< int > & cols ,
				  const std::vector< double > & vals );

 /// the back-end part of write_reserved_rhs(), whose arguments it has
 /// checked
 virtual void set_reserved_rhs( const std::vector< int > & rows ,
				const std::vector< double > & rhs );

 /// the back-end part of write_reserved_col_bounds(), whose arguments it
 /// has checked
 virtual void set_reserved_col_bounds( const std::vector< int > & cols ,
				       const std::vector< double > & lb ,
				       const std::vector< double > & ub );

 /// whether column \p j is a fake dynamic one [see add_fake_cols()]
 [[nodiscard]] bool is_fake_col( int j ) const {
  return( is_backend_col( j ) &&
	  ( j >= static_vars + f_rsv_cols ) );
  }

 /// whether row \p i is a fake dynamic one [see add_fake_rows()]
 [[nodiscard]] bool is_fake_row( int i ) const {
  return( is_backend_row( i ) &&
	  ( i >= static_cons + f_rsv_rows ) );
  }

 /// whether column \p j is of the back-end, reserved or fake
 [[nodiscard]] bool is_backend_col( int j ) const {
  return( ( j >= static_vars ) && ( j < numcols ) &&
          ( j - static_vars < int( idx_to_dvar.size() ) ) &&
          ( ! idx_to_dvar[ j - static_vars ] ) );
  }

 /// whether row \p i is of the back-end, reserved or fake
 [[nodiscard]] bool is_backend_row( int i ) const {
  return( ( i >= static_cons ) && ( i < numrows ) &&
          ( i - static_cons < int( idx_to_dcon.size() ) ) &&
          ( ! idx_to_dcon[ i - static_cons ] ) );
  }

 /// adds \p n fake dynamic columns, appended at the end, and gives the first
 /** The columns numcols, ..., numcols + \p n - 1 (numcols before the call)
  * are fake dynamic ones, with the inert data in the vectors of the problem
  * that are kept; the back-end appends them to its own model. */

 int add_fake_cols( int n );

 /// adds \p n fake dynamic rows, appended at the end, and gives the first
 /** As add_fake_cols(), for the rows. */

 int add_fake_rows( int n );

 /// removes the fake dynamic columns of \p idx
 /** The indices in \p idx are those before the removal, in any order; on
  * return \p idx is sorted and has no repetition, which is the form a
  * back-end removes them in. Each index past a removed one moves down by
  * as many removed ones as come before it [see shifted_index()], as at the
  * removal of dynamic columns. Throws std::invalid_argument if an index is
  * not of a fake dynamic column. */

 void remove_fake_cols( std::vector< int > & idx );

 /// removes the fake dynamic rows of \p idx
 /** As remove_fake_cols(), for the rows. */

 void remove_fake_rows( std::vector< int > & idx );

 /// writes 0 in the entries of \p x of the columns of the back-end
 void zero_backend_cols( std::vector< double > & x ) const {
  if( ! ( f_rsv_cols + f_fake_cols ) )
   return;
  const auto n = std::min( idx_to_dvar.size() ,
                           x.size() > std::size_t( static_vars ) ?
                           x.size() - static_vars : std::size_t( 0 ) );
  for( std::size_t k = 0 ; k < n ; ++k )
   if( ! idx_to_dvar[ k ] )
    x[ static_vars + k ] = 0;
  }

 /// the index of \p i once the sorted \p del is removed, -1 if it is in it
 [[nodiscard]] static int shifted_index( int i ,
                                         const std::vector< int > & del ) {
  const auto it = std::lower_bound( del.begin() , del.end() , i );
  if( ( it != del.end() ) && ( *it == i ) )
   return( -1 );
  return( i - int( it - del.begin() ) );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- PRIVATE FIELDS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*------------- AUXILIARY METHODS FOR POPULATING THE PROBLEM  --------------*/
/*--------------------------------------------------------------------------*/
/** @name Private auxiliary methods
 *
 * These methods are used in load_problem() to read data from the Block.
 * All of them, except scan_objective(), take integer counters as input
 * parameters. That's because they are meant to be used while walking the
 * groups of the Block, and the counters keep track of the elements inside
 * them.
 * @{ */

 /** Scans a dynamic ColVariable and fills the dictionaries accordingly
  *
  * @param var a reference to a ColVariable
  * @param col a counter for variables/columns */

 void scan_dynamic_variable( const ColVariable & var , Index & col );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// fills the dictionaries with one ColVariable, and its bounds, which it
 /// leaves in f_scan_bounds [see f_load_bound]

 void scan_variable( const ColVariable & var , Index & col );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// counts and writes the entries of the columns in the linear case, row
 /// by row

 void fill_columns_by_rows( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Scans a dynamic FRowConstraint and fills the dictionaries accordingly.
  *
  * Notice that empty constraints, i.e., constraints with null function, are by
  * definition equals to zero, so as in some cases it might be useful to
  * handle them, if FRowConstraint::get_function() returns nullptr, then the
  * constraint will be considered since, formally speaking, an empty
  * constraint is linear since the identical function zero is.
  *
  * @param con a reference to a FRowConstraint
  * @param row a counter for constraints/rows */

 void scan_dynamic_constraint( const FRowConstraint & con , Index & row );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// fills the dictionaries and the matrix with one FRowConstraint

 void scan_constraint( const FRowConstraint & con , Index & row );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// writes the bounds of the column \p col of \p var in lb and ub

 void read_column_bounds( const ColVariable & var , int col );

 /// read_column_bounds() out of the OneVarConstraint \p bounds of \p var
 void read_column_bounds( const ColVariable & var , int col ,
			  const std::vector< OneVarConstraint * > & bounds );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the sides \p lo and \p hi of the row of \p con
 /** A relaxed \p con is free, and one with LHS >= RHS has both sides at
  * RHS [see track_inverted_row()]. */

 static void row_bounds( const FRowConstraint & con , double & lo ,
                         double & hi );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// writes the sides of the row \p row of \p con in sense, rhs, rngval
 /** The sides are those of \p con less the terms of it in Variable that are
  * not columns [see #f_out_shift]. */

 void read_row_sides( const FRowConstraint & con , int row );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Fills the dictionaries with the bounds \p bounds of a static ColVariable
  *
  * @param var a reference to a ColVariable
  * @param bounds its OneVarConstraint, in the order of its active stuff */

 void scan_static_variable_bound( const ColVariable & var ,
			 const std::vector< OneVarConstraint * > & bounds );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Scans a dynamic ColVariable to found the associated bound and fills the
  *  dictionaries accordingly
  *
  * @param var a reference to a ColVariable */

 void scan_dynamic_variable_bound( const ColVariable & var );

 /// scan_dynamic_variable_bound() with the bounds \p bounds of \p var
 void scan_dynamic_variable_bound( const ColVariable & var ,
			 const std::vector< OneVarConstraint * > & bounds );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// writes the inert data of the columns reserved at load, from \p col on

 void scan_reserved_cols( Index & col );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// writes the inert data of the rows reserved at load, from \p row on

 void scan_reserved_rows( Index & row );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// removes the columns of the sorted \p del from the numbering
 /** What forget_dynamic_variables() and remove_fake_cols() share: the
  * dictionaries, numcols and the vectors of the problem that are kept. */

 void erase_cols( const std::vector< int > & del );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// removes the rows of the sorted \p del from the numbering
 /** As erase_cols(), for the rows. */

 void erase_rows( const std::vector< int > & del );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// whether the matrix is kept up to date with the structure in place
 /** True after a load_problem() that has built the matrix by columns (no
  * quadratic rows), with no reserved and no fake columns or rows, until
  * clear_problem() releases the matrix: the rows and the columns added or
  * removed then change it [see apply_pending_structure()], and colname and
  * rowname follow them, those added having no name (nullptr). */

 [[nodiscard]] bool structure_tracked( void ) const {
  return( f_csc_track && ( numquadrows == 0 ) && ( f_fake_cols == 0 ) &&
          ( f_fake_rows == 0 ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// whether the queue is small enough to be changed in place
 /** True if the Modification in the queue of the Solver hold at most
  * dblMaxInPlaceQueue times as many changes as the problem has entries
  * [see dblMaxInPlaceQueue]; the queue is counted under its lock, from the
  * first Modification on, and the count stops as soon as it is reached. */

 [[nodiscard]] bool queue_fits_in_place( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the matrix made equal to the rows and columns of now, in one pass
 /** The entries of the removed rows and columns go, the others are
  * renumbered, the rows added and those whose coefficients have changed
  * are read from their LinearFunction and the entries of the columns added
  * in the rows of the matrix come from their FunctionModVars, each column
  * sorted by row and the occurrences of a Variable in the same row summed,
  * as by the load; O( nonzeros ) if anything has changed. A Variable of a
  * row that is not a column sets f_reset. */

 void apply_pending_structure( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// forgets the changes of the matrix waiting for the end of the queue
 void reset_pending_structure( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// marks the row \p i of the matrix to be read again whole
 void dirty_row( int i );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// compares the arrays of the problem with those that a load would give
 /** Compiled only with the macro MILPSolver_CHECK_IN_PLACE: the matrix,
  * the sides, the bounds, the types and the Objective are built again from
  * the Block in the numbering of now, as load_problem() builds them, and
  * compared with those changed in place, as are the dictionaries with the
  * rows and the columns of the Block; std::logic_error says the first
  * difference. */

 void check_in_place( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Scans a FRealObjective and fills the vectors of the LP accordingly.
  * Moreover, since both the CPLEX and SCIP C API does not support the concept
  * of "constant term", all of them, for each Block of the problem, are
  * accumulated in the homonymous variable to provide the updated OF value.
  * All the coefficients and the constant term are multiplied by \p w, the
  * weight of the Objective [see objective_weight()].
  *
  * @param obj a FRealObjective
  * @param w the weight of its Block */

 void scan_objective( const FRealObjective * obj , double w );

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( MILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* MILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------------- End File MILPSolver.h --------------------------*/
/*--------------------------------------------------------------------------*/
