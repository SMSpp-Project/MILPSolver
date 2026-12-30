/*--------------------------------------------------------------------------*/
/*--------------------------- File HiGHSMILPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the HiGHSMILPSolver class.
 *
 * HiGHSMILPSolver implements a general purpose solver that is able to
 * tackle a MILP problem expressed by a Block using HiGHS Optimizer. At
 * the moment, HiGHS is not able to solve MIQP problem. Supports HiGHS
 * versions >= 1.8.0.
 *
 * \author Enrico Calandrini \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; Enrico Calandrini, Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __HiGHSMILPSOLVER_H
 #define __HiGHSMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>
#include <atomic>
#include <exception>
#include <memory>
#include <mutex>

#include <Highs.h>

#include "MILPRelaxationSolver.h"

#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( BOOST_PP_CAT( BOOST_PP_CAT( \
         BOOST_PP_CAT( HiGHS , HIGHS_VERSION_MAJOR ) , \
         HIGHS_VERSION_MINOR ) , HIGHS_VERSION_PATCH ) , _defs.h ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it {

 class LinearFunction;  // forward declaration of LinearFunction

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS HiGHSMILPSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving MILP problems via HiGHS
/** The HiGHSMILPSolver class derives from MILPSolver and extends the
 * base class to solve MILP problems using HiGHS.
 *
 * The HiGHSMILPSolver can be registered to any kind of Block (assuming that
 * it contains a MILP formulation) and it uses the base class functionalities
 * to build a matricial representation of a MILP problem, then it solves it
 * using HiGHS through its Callable Library. Moreover, it implements the
 * interface that MILPSolver provides for processing modifications.
 *
 * The main logic is in compute(). This method copies the vectors that describe
 * the LP problem into a HiGHS instance, it processes the modifications and
 * then solves the problem.
 * get_var_solution() retrieves the values of the variables from HiGHS, saves
 * them into the Block variables and evaluates the objective function.
 *
 * Besides the parameters of MILPSolver, the user can include in the
 * configuration all the options supported by Highs_setIntOptionValue(),
 * Highs_setDoubleOptionValue(), Highs_setStringOptionValue() and
 * Highs_setBoolOptionValue(), under their names in HiGHS, e.g., threads,
 * solver or mip_rel_gap (see the list of options in the documentation of
 * HiGHS for all of them), a bool option being an int parameter. The
 * parameters of Solver that HiGHS has a counterpart of are mapped onto it:
 *
 * - intMaxIter    = mip_max_nodes, the nodes of the branch-and-bound, hence
 *                   of no effect on an LP
 * - intMaxSol     = mip_max_improving_sols, which stops the search once that
 *                   many improving solutions have been found
 * - intMaxThread  = threads; a run whose threads HiGHS cannot create is
 *                   made on one thread [see run_highs()]
 * - intLogVerb    = output_flag
 * - dblMaxTime    = time_limit
 * - dblRelAcc     = mip_rel_gap
 * - dblAbsAcc     = mip_abs_gap
 * - dblFAccSol    = primal_feasibility_tolerance
 * - dblIntFeasTol = mip_feasibility_tolerance
 *
 * while dblRAccSol and dblAAccSol, which HiGHS has no counterpart of, are
 * ignored, dblUpCutOff and dblLwCutOff stop a MIP solve from the callback
 * as soon as the bound or the incumbent of the search reaches them, and on
 * an LP to be minimized dblUpCutOff, which the dual simplex certifies, is
 * given to HiGHS as its objective_bound [see set_lp_cutoff()].
 *
 * A parameter of the back-end and the parameter of Solver mapped onto it
 * are the same parameter: whichever of the two names is set last in the
 * ComputeConfig (its parameters are set in the order they are written, the
 * int ones before the double ones) gives the value. A name that is neither
 * one of SMS++ nor one of the back-end makes set_ComputeConfig() throw
 * std::invalid_argument, unless the ComputeConfig is "relaxed". All the
 * defaults of the mapped parameters are those of the back-end, not those
 * of Solver.
 *
 *
 * The active set QP solver of HiGHS (up to 1.15.1 at least) declares
 * non-convex some convex QPs, e.g., the master problem of a proximal bundle,
 * a single free column with a quadratic term and the others linear, whether
 * it does depending only on the order of the columns, and on some others it
 * stalls for ever (ERGO-Code/HiGHS#3322, fixed by #3325 after 1.15.1, which
 * no release of HiGHS has yet). Hence, while QPWorkaround is true, and for
 * continuous QPs only:
 *
 * - unless qp_iteration_limit is set in the configuration, the active set
 *   is stopped after the largest of QPIterationLimit and QPIterationFactor
 *   times the number of rows and columns of the QP;
 *
 * - a QP whose outcome is neither optimal nor a definite answer (infeasible,
 *   unbounded, time limit) is solved again from scratch, which is what gets
 *   the active set out of a stall, and if it is still not solved with the
 *   other kind of QP solver of HiGHS: the interior point ("solver" =
 *   "ipm"), which HiGHS has for QPs from 1.16 on and which solves some QPs
 *   that the active set of 1.16.1 ends with a solution that is not optimal
 *   (an earlier HiGHS runs the active set again), if the configuration
 *   asks for the active set, and the active set ("qpasm") if it asks for
 *   an interior point ("ipm" or "hipo"), which ends some masters of a
 *   bundle with a level with no definite status; then with the larger
 *   regularizations QPRegularization and QPRetryRegularization of the
 *   Hessian in turn, after the default of HiGHS if the configuration sets
 *   a smaller one, all of them scaled to the Hessian [see below], and last
 *   with the
 *   regularization of the configuration and primal_feasibility_tolerance
 *   raised to QPFeasTol, after which all go back to what they were, the
 *   solution of the last attempt being checked by compute() as with
 *   dblKKTTol, with the tolerance QPFeasTol at least: the active set (up
 *   to 1.15.1 at least) ends some QPs at a point that violates a row by,
 *   say, 7e-6, which HiGHS then calls a solve error (HiGHS 1.16.1 solves
 *   them); the QPs that HiGHS solves at the first attempt are thus
 *   solved exactly as they would be anyway, with the regularization of the
 *   configuration (the 1e-7 of HiGHS by default, which a larger one makes
 *   less precise and slower on many QPs);
 *
 * - a QP that the active set calls unbounded is taken as such only if it
 *   is checked to be (see below), and goes through the same attempts
 *   otherwise: the active set (up to 1.16.1 at least) says so of some
 *   convex QP, which it takes for a nonconvex one, even with all its
 *   columns bounded;
 *
 * - a QP that none of these attempts solves is unbounded if checked to
 *   be, and otherwise compute() returns kError, rather than a solution that
 *   is not there, and writes in the log (if any, with intLogVerb >= 1)
 *   which Solver or stabilization to use instead;
 *
 * - a QP that the active set declares optimal with a value or a
 *   primal-dual objective error that is NaN is not solved, and goes through
 *   the same attempts: the active set (up to 1.15.1 at least) goes through
 *   iterates whose value is NaN on some masters of a bundle method and ends
 *   them optimal at a point that is not the optimum, e.g., when "solver
 *   hipo" is asked for to a HiGHS without HiPO [see
 *   test/test_highs_hipo.cpp], which falls back to the active set;
 *
 * - a QP that the active set declares optimal with a primal-dual objective
 *   error (the info primal_dual_objective_error of HiGHS) larger than
 *   QPObjectiveError is unbounded if checked to be, and otherwise has its
 *   solution checked by compute() as with dblKKTTol, with the tolerance
 *   QPCheckTol at least, and compute() returns kError if it fails: on an
 *   unbounded QP whose Hessian is singular, e.g., the master problem of a
 *   bundle with vertical linearizations, the active set of HiGHS (up to
 *   1.15.1 at least) ends at a finite point with the status optimal and an
 *   error close to 1, which is not optimal, and solving it again with a
 *   larger regularization would make it bounded, hence give a value just
 *   as wrong; on the other hand, the error of a right solution of the
 *   active set is mostly below 1e-5, but it reaches 1e-3 on some, and it
 *   is large on some right ones too (e.g., 5e-2 on a QP with no rows whose
 *   solution is exact), which the check accepts.
 *
 * Both options only act on QPs, and they can be set to any value in the
 * configuration as any other one.
 *
 * The active set QP solver of HiGHS adds qp_regularization_value to every
 * diagonal entry that the Hessian H has (HiGHS gives one to each column), so
 * that the Cholesky factor of the reduced Hessian, which it refuses as
 * non-convex as soon as a pivot is not positive, survives the rounding of a
 * singular one: some primal master problems of a bundle method, whose H is
 * diagonal and singular, are refused, or stall, with a regularization below
 * 1e-7. The value is absolute, and it changes the solution by as much relative
 * to the curvature: a QP whose Hessian is not much larger than 1e-7 is not the
 * QP it was, e.g., the dual master problem of a bundle method with t = 1e-6,
 * whose Hessian is - t I on the direction, is solved with a step shorter by
 * some 10%, which then violates the rows of the master, so that the bundle
 * method never enters the domain of the function; even a Hessian of unit scale
 * is perturbed by 1e-7, which is too much for some master problems. Such a QP
 * needs qp_regularization_value 0 in the configuration (or a value scaled to
 * its Hessian), with which the active set solves it whenever it can factorize
 * the reduced Hessian, and otherwise fails, which leads to the attempts above,
 * whose larger regularizations, which come only after a failure, are anyway
 * multiplied by min{ 1 , min_j { |H_jj| : H_jj != 0 } }, so that an attempt on
 * a tiny Hessian does not return as optimal the solution of another QP.
 *
 * A continuous problem (LP or QP) is checked to be unbounded if it has a
 * feasible point and a direction of recession d along which the objective
 * decreases with H d = 0 (H the Hessian), i.e., if the LP min c' d : H d =
 * 0, d in the cone of the finite bounds and sides of the problem (d_j >= 0
 * for a finite lower bound, A_i d <= 0 for a finite upper side, and so on),
 * - 1 <= d <= 1, solved by HiGHS on a model of its own, has a solution d
 * that is not 0, which is then checked on the problem itself (c' d < 0, the
 * cone up to 1e-7 and H d up to 1e-9 times the largest entry of H), and
 * the feasible point is a solution of the LP with no objective on the rows
 * and the bounds of the problem. A continuous problem that HiGHS calls
 * unbounded or infeasible (its presolve has found it dual infeasible),
 * still so for an LP after a solve without the presolve, is infeasible if
 * that LP is, unbounded if checked to be, and otherwise taken as left
 * Unknown by HiGHS (see below for an LP; a QP is not solved, kError).
 *
 * A continuous LP on which HiGHS ends with model status Unknown or Solve
 * error is solved once more with the other algorithm, the simplex if the
 * "solver" option asks for an interior point and the interior point
 * otherwise, after which "solver" goes back to what it was.
 *
 * A continuous LP that HiGHS still leaves Unknown after all this, or calls
 * optimal with a solution that is not primal feasible, with a dual
 * feasible solution and a primal one whose every violation of a row or
 * of a bound is within primal_feasibility_tolerance plus RoundoffTol times
 * the magnitude of that row or bound (the largest of its finite sides and
 * of its value), is taken as solved: the absolute tolerance of HiGHS cannot
 * be met on rows whose sides are, say, 1e+10, where the rounding of the
 * activity alone exceeds it, and HiGHS calls such an LP Unknown although
 * its solution is optimal up to the rounding [see RoundoffTol].
 *
 * The Modification are applied to the model of HiGHS in place, with every
 * algorithm: the simplex starts from the basis of the previous solve, and
 * HiGHS runs no presolve on an LP that has a valid one; an LP changed since
 * its last run goes to the interior point passed whole again [see
 * pass_model_again()]. A MIP is solved from scratch, its MIP start being
 * the one given, if any, or else the last solution found [see
 * f_incumbent]. The names of the columns and of the rows are given to
 * HiGHS only when a model is written [see f_colname]. The active set QP
 * solver of HiGHS starts each QP from a point that an LP of its own finds,
 * with the presolve: its hot start (qp_allow_hot_start) is not used, since
 * HiGHS (1.15.1 at least) knows it to fail from a point that is not a
 * vertex, as the solutions of the master problems of a bundle mostly are.
 *
 * The dual simplex of HiGHS is described in Q. Huangfu, J. A. J. Hall,
 * "Parallelizing the dual revised simplex method", Math. Program. Comput.
 * 10(1), 2018, 119-142, doi:10.1007/s12532-017-0130-5. */

class HiGHSMILPSolver : public MILPRelaxationSolver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name public types of HiGHSMILPSolver
 * @{ */

 /// enum for integer parameters (options in HiGHS)
 enum int_par_type_HiGHS {
  // note: intCutSepPar has moved to MILPSolver base (enum int_par_type_MILP)
  intFirstHiGHSPar = intLastAlgParMRS ,   ///< first HiGHS int/bool parameter
  /// first allowed new int parameter for derived classes
  intLastAlgParHiGHS = intFirstHiGHSPar + HiGHS_NUM_INT_PARS
  };

 /// enum for double parameters (options in HiGHS)
 enum dbl_par_type_HiGHS {
  /// first HiGHS double parameter
  dblFirstHiGHSPar = dblLastAlgParMRS,
  /// first allowed new double parameter for derived classes
  dblLastAlgParHiGHS = dblFirstHiGHSPar + HiGHS_NUM_DBL_PARS
  };

 /// true if the active set QP solver of HiGHS needs help [see the class]
 /** Whether the next release of HiGHS will contain ERGO-Code/HiGHS#3325 is
  * not known, hence this is true whatever the version of HiGHS.
  *
  * TODO: at the first release of HiGHS with #3325, check that it solves
  * (i) the QPs of tests/MILPSolver/ObjectiveWeight with HiGHSMILPSolver
  * back in its BSPar.txt (-k 15 and 31, which 1.15.1 fails and the branch
  * latest of HiGHS at 5692aaf passes), and (ii) the master problems of
  * ~/GDrive/smspp-archive/hard-masters/lp, which have to give unbounded on
  * the 5 unbounded ones and the values of the README there on bounded27
  * and master3 (ERGO-Code/HiGHS#3393 and #3396, which #3325 does not fix);
  * only when both pass, make that release the minimum version of HiGHS in
  * the CMake files and this false, which also drops the check of
  * QPObjectiveError and the attempts on a bounded QP called unbounded. */
 static constexpr bool QPWorkaround = true;

 /// the regularization of the second attempt at a QP [see the class]
 static constexpr double QPRegularization = 1e-5;

 /// least iteration limit of the active set QP solver [see the class]
 static constexpr int QPIterationLimit = 10000;

 /// iteration limit of the active set QP solver per row and column
 static constexpr int QPIterationFactor = 10;

 /// the regularization of the third attempt at a QP [see the class]
 static constexpr double QPRetryRegularization = 1e-4;

 /// the primal feasibility tolerance of the last attempt at a QP
 /** The last attempt at a continuous QP that the active set has not solved
  * has the regularization of the configuration and primal_feasibility_
  * tolerance raised to QPFeasTol, and its solution, if optimal, is checked
  * by compute() with the tolerance QPFeasTol at least [see the class]. */
 static constexpr double QPFeasTol = 1e-5;

 /// the largest primal-dual objective error of an optimal QP [see the class]
 static constexpr double QPObjectiveError = 1e-3;

 /// the tolerance of the check of an optimal QP with a larger error
 static constexpr double QPCheckTol = 1e-6;

 /// the relative violation of an LP left Unknown taken as rounding
 /** A continuous LP that HiGHS leaves Unknown, or optimal with no primal
  * feasible solution, with a dual feasible solution is taken as solved if
  * no row or bound of it is violated by more than
  * primal_feasibility_tolerance plus RoundoffTol times its magnitude [see
  * the class]. */
 static constexpr double RoundoffTol = 1e-12;

 /// enum for string parameters (options in HiGHS)
 enum str_par_type_HiGHS {
  /// first HiGHS string parameter
  strFirstHiGHSPar = strLastAlgParMRS,
  /// first allowed new string parameter for derived classes
  strLastAlgParHiGHS = strFirstHiGHSPar + HiGHS_NUM_STR_PARS
  };

 /// enum for vector-of-int parameters
 enum vint_par_type_HiGHS {
  /// indices of separation Configurations in the "Configuration DB"
  vintCutSepCfgInd = vintLastAlgParMILP ,
  /// first allowed new vector-of-iint parameter for derived classes
  vintLastAlgParHiGHS
  };

 /// enum for vector-of-string parameters
 enum cstr_par_type_HiGHS {
 /// filenames to define the "Configuration DB"
  vstrConfigDBFName = vstrLastAlgParMILP ,
  /// first allowed new vector-of-string parameter for derived classes
  vstrLastAlgParHiGHS
  };

/*--------------------------------------------------------------------------*/
 // "importing" a few types from Block

 using Subset = Block::Subset;
 
 using c_Subset = Block::c_Subset;

 using Range = Block::Range;

/** @} ---------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 * @{ */

 HiGHSMILPSolver( void );

 ~HiGHSMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Methods derived from base classes
 * @{ */

 // note: the public compute() entry point is inherited from MILPSolver;
 // HiGHSMILPSolver implements only the HiGHS-specific solve in
 // guts_of_compute() below (protected)

 /// returns a valid lower bound on the optimal objective function value
 OFValue get_lb( void ) override;

 /// returns a valid upper bound on the optimal objective function value
 OFValue get_ub( void ) override;

 /// returns the value of the current solution, if any
 OFValue get_var_value( void ) override;

 /// tells whether a solution is available
 bool has_var_solution( void ) override;

 /// writes the current solution in the Block
 /** It throws std::logic_error if HiGHS has no primal information (e.g.,
  * a time limit hit before any solution), rather than writing in the
  * Block the zeros or the stale values that HiGHS then keeps. */
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the primal solution of the last compute(), by column [see
 /// MILPSolver::get_col_solution()]
 void get_col_solution( std::vector< double > & x ) override;

 /// the basis of the last solve of an LP
 /** A MILPSolverState with the statuses of the columns and of the rows of
  * the model of HiGHS (the slacks of the free rows included [see
  * bind_free_rows()]), nullptr if HiGHS has no valid basis or the problem
  * has a quadratic objective: the QP solver of HiGHS starts from a basis
  * only together with a primal solution that is feasible for the new
  * bounds [see qp_allow_hot_start], which that of another node (say, the
  * father of a node of a branch-and-bound) is not. */

 [[nodiscard]] State * get_State( void ) const override;

 /// the basis the next solve of an LP starts from
 /** A MILPSolverState of a HiGHSMILPSolver of the same size as the model,
  * which the next solve gives HiGHS (Highs_setBasis()), unless the problem
  * has a quadratic objective by then; any other State is ignored. */

 void put_State( const State & state ) override;

 /// as put_State( const State & ), moving the statuses
 void put_State( State && state ) override;

 /// writes a given solution vector in the Block
 /** Implementation of get_var_solution() taking the values of the solution
  * to be written in the Block out of a std::vector< double > at least as
  * long as there are columns (no checks performed). */
 void get_var_solution( const std::vector< double > & x );

 /// tells whether an unbounded direction is available
 bool has_var_direction( void ) override;

 /// writes the current unbounded direction in the Block
 void get_var_direction( Configuration * dirc = nullptr ) override;

 /// tells whether a dual solution is available
 bool has_dual_solution( void ) override;

 /// tells whether the current dual solution is feasible
 bool is_dual_feasible( void ) override;

 /// writes the current dual solution in the Block
 /** It throws std::logic_error if HiGHS has no dual information (as after
  * a MIP), rather than writing in the Block the zeros or the stale values
  * that HiGHS then keeps; duals that HiGHS has and that are not feasible
  * are written, is_dual_feasible() telling them apart. */
 void get_dual_solution( Configuration * solc = nullptr ) override;

 /// tells whether a dual unbounded direction is available
 bool has_dual_direction( void ) override;

 /// writes the current dual unbounded direction in the Block
 void get_dual_direction( Configuration * dirc = nullptr ) override;

 /// writes the LP on the specified file
 void write_lp( const std::string & filename ) override;

 /// returns the number of nodes used to solve a MIP
 [[nodiscard]] int get_nodes( void ) const override;

 /// clears the HiGHS instance
 void clear_problem( unsigned int what ) override;

 /// loads the problem into HiGHS
 void load_problem( void ) override;

 /// true while HiGHS has the slacks of the free rows: HiGHS is loaded again
 /** While the model of HiGHS has the slack columns of the free rows [see
  * bind_free_rows()], which no Modification knows of, the problem is
  * loaded again as soon as a Modification is pending. With the interior
  * point the Modification are applied in place, as with the simplex, and
  * the changed model is passed to HiGHS again whole before it is solved
  * [see pass_model_again()]. */

 bool reload_on_modification( void ) override;

 /** 
 * Adds a single MIP starts to a MIP problem. This function allows the solver 
 * to receive a single set of starting values by providing vectors of variable 
 * indices and corresponding values.
 * 
 * NOTE: Partial solutions are allowed. In such cases, the solver will attempt 
 * to infer values for the unspecified variables.
 */
void add_mip_starts( 
  std::vector< std::vector<int> > varidxs, 
  std::vector< std::vector<double> > varvalues ) override;

 #ifdef MILPSolver_DEBUG
  /// check the dictionaries for inconsistencies
  void check_status( void ) override;
 #endif
 
/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling parameters
 * @{ */

 using MILPRelaxationSolver::set_par;  // restore the hidden overloaded methods
 using MILPRelaxationSolver::get_int_par;
 using MILPRelaxationSolver::get_dbl_par;
 using MILPRelaxationSolver::get_str_par;
 using MILPRelaxationSolver::get_vint_par;
 using MILPRelaxationSolver::get_vstr_par;

 /// sets an integer parameter with the given value
 /** Set the "int" parameters specific of HiGHSMILPSolver, together with the
  * parameters of MILPSolver that HiGHSMILPSolver actually "listens to" and all
  * parameters supported by HiGHS:
  *
  * - intCutSepPar [0]: coded bit-wise; only bit 2 is supported:
  *
  *   bit 0-1: if either is set, a MIP solve throws std::runtime_error, since
  *            the callback of HiGHS cannot give user cuts to the
  *            branch-and-bound
  *
  *   bit 2 : 1 (+4) if the Block separates lazy constraints at each
  *           improving solution found by HiGHS; the callback of HiGHS
  *           cannot give them to the engine either, hence the solution
  *           of the solve may violate them, and a warning is printed on
  *           std::cerr when any is found
  *
  *   the higher bits are not read.
  *
  *   See vintCutSepCfgInd for properly setting Configurations for the
  *   corresponding calls to generate_dynamic_constraint(). */

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets a double parameter with the given value
 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets a string parameter with the given value
 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets a vector-of-int parameter with the given value
 /** Set the vector-of-int parameters specific of HiGHSMILPSolver:
  *
  * - vintCutSepCfgInd [empty]: sets the Configuration for the various user
  *                             cuts / lazy constraints separations (see
  *   intCutSepPar) in terms of their indices in the "Configuration DataBase"
  *   (see vstrConfigDBFName). In particular:
  *
  *   = the 1st element sets the Configuration to be passed to
  *     generate_dynamic_constraint() when user cuts are to be separated at
  *     the root node
  *
  *   = the 2nd element sets the Configuration to be passed to
  *     generate_dynamic_constraint() when user cuts are to be separated at
  *     any other node except the root
  *
  *   = the 3rd element sets the Configuration to be passed to
  *     generate_dynamic_constraint() when user lazy constraints are to be
  *     separated for any feasible solution
  *
  *   If the passed vector is shorter than 3 elements, any missing ones are
  *   treated as "pass no Configuration" (nullptr). Similarly, if one entry
  *   is either negative or >= the size of the "Configuration DataBase", then
  *   "pass no Configuration" is assumed. */

 void set_par( idx_type par , std::vector< int > && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets a vector-of-string parameter with the given value
 /** Set the vector-of-string parameters specific of HiGHSMILPSolver :
  *
  * - vstrConfigDBFName [empty]: provides file names used to construct the
  *                              "Configuration DataBase" that can be used
  *   to configure some operations on the underlying Block (e.g., user cuts
  *   or lazy constraints separation). Each entry in the vector is used as
  *   a filename out of which load a Configuration object that is then
  *   stored. This Configuration object is then "named" with the index that
  *   the filename has in this vector of string, so that it can be used for
  *   possibly multiple tasks. Note that it is assumed that using the
  *   Configuration objects does not change them. Note that the file names
  *   can actually be empty or "wrong", in which case nullptr is used. */

 void set_par( idx_type par , std::vector< std::string > && value ) override;

/*--------------------------------------------------------------------------*/
 /// returns the number of integer parameters
 [[nodiscard]] idx_type get_num_int_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of double parameters
 [[nodiscard]] idx_type get_num_dbl_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of string parameters
 [[nodiscard]] idx_type get_num_str_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of vector-of-int parameters
 [[nodiscard]] idx_type get_num_vint_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of vector-of-string parameters
 [[nodiscard]] idx_type get_num_vstr_par( void ) const override;

/*--------------------------------------------------------------------------*/
 /// returns the default value of the specified integer parameter
 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the default value of the specified double parameter
 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /** Returns the default value of the specified string parameter
  * @note
  * Due to a limit in the implementation, the string referenced by
  * the return value is *overwritten* each time the method is called with
  * par as a HiGHS option. */
 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the default value of the specified vector-of-int parameter
 [[nodiscard]] const std::vector< int > & get_dflt_vint_par( idx_type par )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the default value of the specified vector-of-string parameter
 [[nodiscard]] const std::vector< std::string > & get_dflt_vstr_par(
					       idx_type par ) const override;

/*--------------------------------------------------------------------------*/
 /// returns the value of the specified integer parameter
 [[nodiscard]] int get_int_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value of the specified double parameter
 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /** returns the value of the specified string parameter
  * @note
  * Due to a limit in the implementation, the string referenced by
  * the return value is *overwritten* each time the method is called with
  * par as a HiGHS option. */
 [[nodiscard]] const std::string & get_str_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value of the specified vector-of-int parameter
 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override;
 
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value of the specified vector-of-string parameter
 [[nodiscard]] const std::vector< std::string > & get_vstr_par( idx_type par )
  const override;
 
/*--------------------------------------------------------------------------*/
 /// returns the index of the int parameter with the specified name
 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /** returns the name of the int parameter with the specified index
  * @note
  * Due to a limit in the implementation, the string referenced by
  * the return value is *overwritten* each time the method is called with
  * par as a HiGHS option. */
 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/
 /// Returns the index of the double parameter with the specified name
 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /** returns the name of the double parameter with the specified index
  * @note
  * Due to a limit in the implementation, the string referenced by
  * the return value is *overwritten* each time the method is called with
  * par as a HiGHS option. */
 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/
 /// returns the index of the string parameter with the specified name
 [[nodiscard]] idx_type
  str_par_str2idx( const std::string & name ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /** Returns the name of the string parameter with the specified index
  * @note
  * Due to a limit in the implementation, the string referenced by
  * the return value is *overwritten* each time the method is called with
  * par as a HiGHS option. */
 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/
 /// returns the index of the vector-of-int parameter with the specified name
 [[nodiscard]] idx_type vint_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the name of the vector-of-int parameter with the specified index
 [[nodiscard]] const std::string & vint_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/
 /// returns the index of the vector-of-string parameter with the given name
 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the name of the vector-of-string parameter with the given index
 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/

 double up_cut_off( void ) const { return( UpCutOff ); }

 double lw_cut_off( void ) const { return( LwCutOff ); }

/*--------------------------------------------------------------------------*/
 /// callback implemented as a method of the class 
 /** The implementation of HiGHS "generic" callback, which is used to check
  * for having reached prescribed upper/lower bounds and for user cuts / lazy
  * constraint separation, just calls this method.
  *
  * IMPORTANT NOTE: At the moment (HiGHS version 1.10) HiGHS developers are
  * still working on enabling user cuts and/or lazy constraints. Thus,
  * this version of the callback simply supports basic checks as upper/lower 
  * bounds.
  *
  * The method throws nothing, since it is called by HiGHS: an exception of
  * the separation (or of HiGHS) is kept, HiGHS is asked to stop, and the
  * exception is thrown again by compute() once Highs_run() has returned. */

 int callback( const int callback_type,
    const HighsCallbackDataOut* data_out,
    HighsCallbackDataIn* data_in ) noexcept;
 
/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// why HiGHS refuses quadratic rows [see load_problem()]
 [[nodiscard]] std::string quad_rows_refusal( void ) const override {
  return( "HiGHS cannot solve QCP models" );
  }

 /// HiGHS back-end solve, called by MILPSolver::compute()
 /** Performs the actual HiGHS optimisation. Locking, Modification
  * processing and the LP cut-separation loop (intRelaxIntVars == 2) are
  * all handled by MILPSolver::compute(). An LP that HiGHS leaves Unknown
  * is solved again from scratch, one found unbounded again without the
  * presolve, one still Unknown or with a solve error again by the other
  * algorithm (the interior point after the simplex, and vice versa), and
  * one still so by the primal simplex from scratch without the presolve
  * [see run_primal_simplex()]; only then is it reported as kError. A limit
  * set by the configuration gives kStopTime or kStopIter as it is. */

 int guts_of_compute( void ) override;

/*--------------------------------------------------------------------------*/
 /// gives the back-end the limit out of the estimate of the optimal value
 /** The limit [see MILPSolver::set_objective_limit()] becomes the
  * objective_bound option of HiGHS, without the constant of the objective,
  * which HiGHS lacks; HiGHS acts on it only when minimizing, and a
  * maximization is given nothing. Returns false if a limit is set already
  * that is not weaker. */

 bool set_objective_limit( double limit ) override;

 /// gives back the limit that set_objective_limit() has changed
 void reset_objective_limit( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// answers compute() from the optimal basis of the last solve, if it can
 /** The last solve of an LP that has ended optimal has left its solution,
  * its basis and the bounds it was solved with [see keep_basis()]. The
  * nonbasic variables whose bounds have changed since are moved to their
  * new bound, on the side of their status, which keeps the basis dual
  * feasible if the bound is finite and the sign of the reduced cost is that
  * of the side; the basic ones then move by the solution of one system with
  * the factorization HiGHS has (Highs_getBasisSolve()), whose right-hand
  * side is the delta of the bounds. If all basic variables are within their
  * bounds up to primal_feasibility_tolerance, the new solution is optimal,
  * its value is the last one plus the costs times the moves, and it
  * becomes the one kept; otherwise its value is the dual bound of the basis
  * [see intCertifyBasis]. HiGHS itself is not called: the solution is read
  * from what is kept until the next solve. */

 int certify_bounds( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the dual bound of a model stopped by a limit, \p none if there is none
 /** Returns the dual bound HiGHS has reached when a limit stopped it on a
  * MIP, i.e., the bound of the search, which is a lower bound for a
  * minimization and an upper bound for a maximization, and the cutoff for
  * a continuous model that the dual simplex stopped at it [see
  * set_lp_cutoff()]; \p none (-INF or +INF) for any other continuous model,
  * i.e., one with no integer variables or with them relaxed, since an LP
  * stopped by any other limit has no such bound. */

 OFValue stopped_dual_bound( OFValue none );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// gives a continuous model the cutoff of this Solver, if any
 /** The cutoff on the lower bound that the dual simplex certifies in a
  * minimization, i.e., dblUpCutOff, becomes the option objective_bound of
  * HiGHS, the solver the dual simplex and the presolve off, since the bound
  * is not acted upon in the solve of a presolved model (nor in that of a
  * maximization, which is then solved as it is): when the dual objective
  * passes it the solve stops, with model status
  * ObjectiveBound, with the cutoff as the bound and the dual solution it
  * has, which is feasible and gives, say, a valid Benders cut. A model with
  * a quadratic part, or with integer variables that are not relaxed, is
  * left alone. Returns whether it did, in which case reset_lp_cutoff()
  * gives back the options there were. */

 bool set_lp_cutoff( void );

 /// gives back the options set_lp_cutoff() has changed
 void reset_lp_cutoff( void );

/*--------------------------------------------------------------------------*/

 /** @name Get variable bounds for the problem
  *
  * The following two methods retrieve the upper and lower bound for the
  * given variable considering both the Variable bounds and all the active
  * OneVarConstraints active for that Variable.
  *  @{ */

 /// gets the LB for the given variable in the problem
 double get_problem_lb( const ColVariable & var ) const override;

 /// gets the UB for the given variable in the problem
 double get_problem_ub( const ColVariable & var ) const override;

 /// gets both bounds for the given variable in the problem
 std::array< double , 2 > get_problem_bounds( const ColVariable & var )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS FOR MODIFYING THE PROBLEM -------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for modifying the constructed HiGHS problem
 *
 *  These methods implement the "Modification interface" of MILPSolver, so
 *  that all Modification are applied to the HiGHS formulation.
 *  @{ */

 /// handles a Variable Modification
 void var_modification( const VariableMod * mod ) override;

 /// handles an Objective Modification
 void objective_modification( const ObjectiveMod * mod ) override;

 /// handles a Constraint Modification
 void const_modification( const ConstraintMod * mod ) override;

 /// handles a bound (OneVarConstraint) Modification
 void bound_modification( const OneVarConstraintMod * mod ) override;

 /// writes the bounds of the column of \p var in the solver only
 bool write_col_bounds( const ColVariable & var ) override;

 bool can_write_col_bounds( void ) override { return( true ); }

 /// the costs are written in the solver by
 /// Highs_changeColsCostByRange() [see set_linear_objective()]
 bool can_write_obj_coefs( void ) override { return( true ); }

 /// the reserved rows and columns are written by Highs_changeCoeff() and
 /// Highs_changeRowsBoundsBySet() [see MILPSolver::reserved_slots()]
 /** False while the interior point may solve the model, i.e., with
  * ipm_on_lp(), intIPMFallback, or once bind_free_rows() has changed the
  * model, which gives an empty free row the sides -1 and 1, and a slack
  * to a free row with entries; the methods that write them work in any
  * case. */
 bool can_write_reserved_slots( void ) override {
  return( ( ! ipm_on_lp() ) && ( ! free_rows_bound() ) &&
	  ( ipm_fallback == 0 ) );
  }

 void set_reserved_coefs( const std::vector< int > & rows ,
			  const std::vector< int > & cols ,
			  const std::vector< double > & vals ) override;

 void set_reserved_rhs( const std::vector< int > & rows ,
			const std::vector< double > & rhs ) override;

 void set_reserved_col_bounds( const std::vector< int > & cols ,
			       const std::vector< double > & lb ,
			       const std::vector< double > & ub ) override;

 /// adds the whole column of each of the given Variable in one operation
 /** The columns, with their entries, costs and bounds, go in one
  * Highs_addCols(), and their integrality in one
  * Highs_changeColsIntegralityBySet(): the entries are read from the
  * sub-Modification of the groups, exactly as the handlers read them one by
  * one [see MILPSolver::add_columns()]. */

 bool add_columns( const std::vector< Variable * > & vars ,
           const std::vector< const GroupModification * > & gmods ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// removes the whole column of each of the given Variable in one operation
 /** One deletion for all the columns, and none of the coefficients is
  * touched: the deletion takes them away [see
  * MILPSolver::remove_columns()]. */

 bool remove_columns( const std::vector< Variable * > & vars ,
                      const GroupModification * gmod ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// what is read: what MILPSolver reads, and a VariableGroupMod whole
 /** remove_columns() deletes the columns, and the coefficients with them,
  * hence the removal of the coefficients from the Constraint and the
  * Objective is of no use here [see Modification::eVariableOp]. */

 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  return( MILPSolver::concerned_by() | Modification::eVariableOp );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the linear coefficients of a whole group in one operation
 /** The costs go out with one Highs_changeColsCostBySet(), with the old cost
  * of each column read once for the whole group and the deltas of a column
  * the group touches more than once summed; the entries of the rows go one by
  * one, HiGHS having no set-based call for them [see
  * MILPSolver::change_coefficients()]. */

 bool change_coefficients(
               const std::vector< const FunctionMod * > & mods ) override;

 /// One Highs_changeColsBoundsBySet() for the whole set of fixings
 /** Fixing a column is writing its two bounds; a batch carrying a
   * change of integrality is refused [see
   * MILPSolver::change_variables()]. */

 bool change_variables(
             const std::vector< const VariableMod * > & mods ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the bounds of a whole group of columns in one operation
 /** One Highs_changeColsBoundsBySet() for all of them [see
  * MILPSolver::change_bounds()]. */

 bool change_bounds(
        const std::vector< const OneVarConstraintMod * > & mods ) override;

 /// writes the sides of a whole group of rows in one operation
 /** One Highs_changeRowsBoundsBySet() for all of them; relaxing and enforcing
  * a Constraint are left to the one-by-one path [see
  * MILPSolver::change_sides()]. */

 bool change_sides(
        const std::vector< const RowConstraintMod * > & mods ) override;

 /// handles a Function Modification applied to the Objective
 void objective_function_modification( const FunctionMod * mod ) override;

 /// handles a Function Modification applied to a Constraint
 void constraint_function_modification( const FunctionMod * mod ) override;

 /// the linear coefficients of the Objective changed in place
 void set_linear_objective( const std::vector< double > & obj ) override;

 /// coefficients of the matrix changed in place
 void set_quadratic_objective( const std::vector< int > & cols ,
                               const std::vector< double > & vals ) override;

 void set_matrix_coefficients(
	    const std::vector< const FRowConstraint * > & rows ,
	    const std::vector< int > & cols ,
	    const std::vector< double > & vals ) override;

 /// handles a Function Variable Modification applied to the Objective
 void objective_fvars_modification( const FunctionModVars * mod )
  override;

 /// takes the Variable that \p mod removes out of the Function of an
 /// Objective, leaving the coefficients of the other ones, by the changes
 /// that \p mod carries [see MILPSolver::removal_deltas()] or, if it has
 /// none, by setting the coefficients to those of the objective as it is
 /// [see MILPSolver::objective_coefficients()]
 void remove_from_objective( const FunctionModVars * mod );

 /// handles a Function Variable Modification applied to a Constraint
 void constraint_fvars_modification( const FunctionModVars * mod )
  override;

 // handles a dynamic Modification
 // no point in defining it, just calls the base class method
 // void dynamic_modification( const BlockModAD * mod ) override;

 /// adds a single new dynamic FRowConstraint
 void add_dynamic_constraint( const FRowConstraint * con ) override;

 /// batch-adds a sequence of new dynamic FRowConstraints
 /** Override the default loop implementation by routing the whole
  * batch through a single Highs_addRows call, which avoids the
  * per-row overhead of repeatedly touching the back-end's internal
  * model when a BlockModAdd<FRowConstraint> arrives with many rows. */

 void add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons ) override;

 /// adds a single new dynamic bound (OneVarConstraint)
 void add_dynamic_bound( const OneVarConstraint * con ) override;

 /// adds a single new dynamic ColVariable
 void add_dynamic_variable( const ColVariable * var ) override;

 /// adds the given dynamic ColVariable with one Highs_addVars()
 void add_dynamic_variables(
            const std::vector< const ColVariable * > & vars ) override;

 /// removes a single dynamic FRowConstraint
 void remove_dynamic_constraint( const FRowConstraint * con ) override;

 /// removes the given dynamic FRowConstraint with one Highs_deleteRowsBySet()
 void remove_dynamic_constraints(
            const std::vector< const FRowConstraint * > & cons ) override;

 /// removes a single dynamic ColVariable
 void remove_dynamic_variable( const ColVariable * var ) override;

 /// removes the given dynamic ColVariable with one Highs_deleteColsBySet()
 void remove_dynamic_variables(
            const std::vector< const ColVariable * > & vars ) override;

 /// removes a single dynamic bound (OneVarConstraint)
 void remove_dynamic_bound( const OneVarConstraint * con ) override;

/** @} ---------------------------------------------------------------------*/
/*----------------------- METHODS FOR CUT SEPARATION -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for separating user cuts / lazy constraints
 *  @{ */

 /** From within the callback, writes the rows that separate_in_callback()
  * gives with the given Configuration (the dynamic Constraint just added by
  * generate_dynamic_constraints() and the violated ones of the pool) under
  * the form needed to be added as user cuts or lazy constraints (which is
  * the same).
  *
  * Note that all vectors are supposed to be empty at the beginning of the
  * call, and they will still be empty if no cuts are found. */

 void perform_separation( Configuration * cfg ,
			  std::vector< int > & rmatbeg ,
			  std::vector< int > & rmatind ,
			  std::vector< double > & rmatval ,
			  std::vector< double > & rhs , 
			  std::vector< char > & sense );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the callback cannot give lazy constraints, hence it never gives back
 /// the pool, whose rows are added to the model before each solve

 bool cut_pool_enforced( void ) const override { return( false ); }

 /// the solution of a continuous QP may be checked [see QPWorkaround]
 bool may_check_solution( void ) const override {
  return( QPWorkaround && ( q_hessian_nnz > 0 ) && ( int_vars == 0 ) );
  }

/** @} ---------------------------------------------------------------------*/
 /// maps a Solver integer parameter into a HiGHS one
 /** Maps the Solver integer parameter \p par into a HiGHS one (or bool);
  * returns a string with the HiGHS option name */
 std::string highs_int_par_map( idx_type par ) const;
 
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// maps a Solver double parameter into a HiGHS one (or 0)
 std::string highs_dbl_par_map( idx_type par ) const;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 void * highs;  ///< Highs instance

 bool f_callback_set;  // true if the callback has been set
 bool f_mip_start = false;       ///< a MIP start waits for the next run
 bool f_lp_cutoff_stop = false;  ///< stopped at set_lp_cutoff()'s bound
 bool f_roundoff_optimum = false;  ///< an Unknown LP solved up to rounding
 double f_saved_cutoff = 0;       ///< objective_bound before set_lp_cutoff()
 double f_saved_est_limit = 0;    ///< objective_bound before
                                  ///< set_objective_limit()
 HighsInt f_saved_strategy = 0;   ///< simplex_strategy before it
 std::string f_saved_solver;      ///< solver before it
 std::string f_saved_presolve;    ///< presolve before it

 // note: CutSepPar is now an inherited member of MILPSolver base

 /** vector containing the indices of the Configuration for the various
  * user cuts / lazy constraints separations in the "Configuration DB" */
 std::vector< int > CutSepCfgInd;

 /** vector containing the filenames used to load of the Configuration of
  * the "Configuration DB" */
 std::vector< std::string > ConfigDBFName;

 /// the "Configuration DB" istself
 std::vector< Configuration * > v_ConfigDB;

 /// the mutex to ensure that Highs threads do not overstep in the callback
 /** Since Highs is multi-threaded, lock()-ing the Block with the f_id of
  * HighsMILPSolver is not enough to prevent concurrent access to it. This is
  * an issue in che callback(), in particular when user cuts / lazy
  * constraints separation is required, and therefore 1) a solution has to
  * be written in the Variable, 2) generate_dynamic_constraints() has to be
  * called, which may cause the addition of new dynamic Constraint to the
  * Block. Thus, HighsMILPSolver will use this mutex to ensure mutual exclusion
  * of the Highs threads for the critical sections of the callback(). */
 std::mutex f_callback_mutex;

 std::atomic< bool > f_cb_failed{ false };
 ///< true if callback() has caught an exception, kept in f_cb_exception

 std::exception_ptr f_cb_exception;
 ///< the first exception caught by callback(), thrown again by compute()

 int guts_of_callback( const int callback_type ,
		       const HighsCallbackDataOut * data_out ,
		       HighsCallbackDataIn * data_in );
 ///< the body of callback(), which may throw

 /// the Hessian of the objective, one element per column of the model
 /** HiGHS only takes the Hessian as a whole, so this is the copy that every
  * change is applied to before it is passed again [see pass_hessian()]. The
  * element j holds the pairs ( i , value ) of column j with i >= j, ordered
  * by i, i.e., the lower triangle with the diagonal first; the elements
  * follow the columns of the model as they are added and removed, and so do
  * the indices in the pairs. */
 std::vector< std::vector< std::pair< int , double > > > q_hessian;

 /// the number of nonzeros in q_hessian
 int q_hessian_nnz = 0;

 /// true if q_hessian has changed since it was last passed to HiGHS
 bool f_hessian_changed = false;

 /// the basis given by put_State(), until the next solve [see
 /// restore_basis()]
 std::vector< HighsInt > f_col_basis;
 std::vector< HighsInt > f_row_basis;

 /// gives HiGHS the basis of put_State(), if any, on an LP of its size
 void restore_basis( void );

 /// the linear costs of the columns of HiGHS, one element per column
 /** What HiGHS has, so that a change by a delta needs not read the old cost
  * back [see change_obj_costs()]; it follows the columns of HiGHS as they
  * are added and removed, the slacks of the free rows included [see
  * bind_free_rows()]. */
 std::vector< double > col_cost;
  
 /** @name Handling of Highs parameters (options)
  *
  * The following maps are used to keep a relationship between SMS++ parameter
  * system and HiGHS options. This allows us to use HiGHS options
  * (See HiGHS List of options on HiGHS Documentation) as they were SMS++
  * parameters with the same names, for example in configuration files.
  *
  * Note: since SMS++ does not support bool parameters, both int and
  *       bool HiGHS options are handled as SMS++ int parameters.
  * @{ */

 const static std::array< std::string , HiGHS_NUM_INT_PARS >
  SMSpp_to_HiGHS_int_pars;
 const static std::array< std::string , HiGHS_NUM_DBL_PARS >
  SMSpp_to_HiGHS_dbl_pars;
 const static std::array< std::string , HiGHS_NUM_STR_PARS >
  SMSpp_to_HiGHS_str_pars;

 const static std::array< std::pair< std::string , int > , HiGHS_NUM_INT_PARS >
  HiGHS_to_SMSpp_int_pars;
 const static std::array< std::pair< std::string , int > , HiGHS_NUM_DBL_PARS >
  HiGHS_to_SMSpp_dbl_pars;
 const static std::array< std::pair< std::string , int > , HiGHS_NUM_STR_PARS >
  HiGHS_to_SMSpp_str_pars;

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 double UpCutOff;  ///< externally set upper cutoff to terminate
 double LwCutOff;  ///< externally set lower cutoff to terminate

 int n_free_slacks;  ///< slack columns of the free rows in HiGHS

 /// the free rows with no entries given the sides -1 and 1 in HiGHS
 /** [see bind_free_rows()] */
 std::vector< HighsInt > f_free_ranged;

/*--------------------------------------------------------------------------*/
 /// appends n fake dynamic columns, fixed to 0 with no cost
 /** The columns of MILPSolver::add_fake_cols() in HiGHS too; returns the
  * index of the first one. */
 int highs_add_fake_cols( int n );

 /// appends n fake dynamic rows, empty and free
 /** The rows of MILPSolver::add_fake_rows() in HiGHS too; returns the
  * index of the first one. */
 int highs_add_fake_rows( int n );

 /// removes the fake dynamic columns idx, in MILPSolver and in HiGHS
 /** [see MILPSolver::remove_fake_cols()] */
 void highs_remove_fake_cols( std::vector< int > & idx );

 /// removes the fake dynamic rows idx, in MILPSolver and in HiGHS
 /** [see MILPSolver::remove_fake_rows()] */
 void highs_remove_fake_rows( std::vector< int > & idx );

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /** Returns the SMS++ status corresponding to the given
  * HiGHS status returned by Highs_getModelStatus() in case of a LP/QP. */
 static int decode_model_status( int status );

 /** Reloads a constraint.
  * To be used as fallback method for constraint FunctionMods. */
 // void reload_constraint( const LinearFunction * lf );

 /** Reloads the objective.
  * To be used as fallback method for objective FunctionMods. */
 // void reload_objective( Function * f );

 /// update problem type: false for a linear one, true for a quadratic one
 void update_problem_type( bool quad );

 // get the right Configuration for ci = 0, 1, 2
 Configuration * get_cfg( Index ci ) const;

 /** Create the structures used to provide the quadratic objective matrix 
  * to HiGHS with the function Highs_passHessian(). */
 void generate_qobj_hessian( void );

 /// adds delta to the entry ( i , j ) of the Hessian, removing it if it zeroes
 void add_to_hessian( int i , int j , double delta );

 /// sets the entry ( i , j ) of the Hessian to value, zero meaning removed
 void set_hessian( int i , int j , double value );

 /// the columns del of the model are gone: so are they in the Hessian
 /** del is strictly increasing; the other indices move down by as many
  * columns of del as come before them. HiGHS does the same to its own
  * Hessian when it deletes the columns, so it is passed again only if it
  * is left with no nonzero, which HiGHS would still take for a QP. */
 void remove_hessian_columns( const std::vector< HighsInt > & del );

 /// deletes the columns cols, strictly increasing, from HiGHS and its copies
 /** The costs and the Hessian follow [see col_cost and q_hessian]; the
  * dictionaries of MILPSolver are left to the caller. */
 void delete_columns( const std::vector< HighsInt > & cols );

 /// appends the columns of vars to the model, with one Highs_addCols()
 /** Records vars in the dictionaries [see
  * MILPSolver::register_dynamic_variables()] and gives HiGHS their columns
  * with their bounds, the costs cost (all zero if it is empty) and the
  * entries in ( start , index , value ), column-wise with no repeated row
  * in a column (all empty if there are none); the integer ones then get
  * their type in one Highs_changeColsIntegralityBySet(). */
 void append_columns( const std::vector< const ColVariable * > & vars ,
                      const std::vector< double > & cost ,
                      const std::vector< HighsInt > & start ,
                      const std::vector< HighsInt > & index ,
                      const std::vector< double > & value );

 /// calls Highs_run(), sizing again the scheduler of HiGHS if needed
 /** A run whose scheduler cannot create its threads, which is tried before
  * HiGHS creates them, is made on one thread, as one whose scheduler throws
  * std::system_error all the same is made again, "threads" being given back
  * afterwards. */

 int run_highs( void );

 /// keeps the solution and the basis of an optimal LP [see BasisCert]
 /** Called at the end of guts_of_compute() when intCertifyBasis is
  * positive: f_cert is filled if the model is an LP with no slack of free
  * rows, solved to optimality by the simplex, with a valid basis and a
  * factorization of it, and emptied otherwise. */
 void keep_basis( int m_status );

 /// the value of the solution or the bound that f_cert has given
 OFValue certified_value( bool lower ) const;

 /// solves the LP again by the primal simplex, from scratch, no presolve
 /** Solves the LP once more by the primal simplex, without the basis of
  * the previous runs and without the presolve, then gives the options
  * solver, simplex_strategy and presolve back the values they had; returns
  * the model status of HiGHS. It is the last attempt of guts_of_compute()
  * at an LP that the dual simplex and the interior point have left with no
  * answer (Unknown or SolveError): the phase 1 of the primal simplex is
  * what proves an LP infeasible when the dual simplex fails to. */
 int run_primal_simplex( void );

 /// whether HiGHS solves the current model with its interior point
 /** True on an LP (no integer columns, no Hessian) when solver is ipm, ipx
  * or hipo or run_centring is set, i.e., when HiGHS hands the LP to IPX
  * (or to HiPO, which builds it the same way). */
 bool ipm_on_lp( void );

 /// whether HiGHS solves the current model with an interior point
 /** As ipm_on_lp(), on a continuous QP as well: HiPO builds the problem
  * of a QP as that of IPX for an LP [see bind_free_rows()]. */
 bool ipm_on_continuous( void );

 /// gives each row of HiGHS with no finite side a free slack column
 /** Up to HiGHS 1.15.1, the LP that HiGHS builds for IPX drops the rows
  * with no finite side and renumbers the others, yet puts the slack column
  * of a row with two different finite sides in the row with its original
  * index, and reads past the end of the list of free rows when one is not
  * the last row (ERGO-Code/HiGHS#3319, fixed after 1.15.1): the interior
  * point then solves another LP, which it may say infeasible when it is
  * not, or fails. HiPO builds its problem the same way, that of a QP as
  * well, and there the read past the end corrupts the heap (a double free
  * in hipo::PreprocessEmptyRows::apply() on some masters of a bundle
  * method), hence the same is done on a QP that it solves [see
  * ipm_on_continuous()]. Each such row becomes the equality a'x + s = 0 with a
  * free slack s appended as the last column, which IPX keeps as it is: the
  * rows keep their index, the slack has cost 0, and the dual value of the
  * row is 0, as that of a free row. A free row with no entries, e.g., one
  * of the back-end [see MILPSolver::is_backend_row()], needs no
  * slack: its sides become -1 and 1, which its activity 0 never reaches,
  * so that its dual value is 0 too [see f_free_ranged]. The columns of
  * HiGHS are then more than those of the Block, and are cut to numcols
  * wherever a solution is read; the slacks and the sides go when the
  * problem is loaded again, which any Modification does as long as they
  * are there [see reload_on_modification()], so that a column added after
  * them is never put after a slack. */
 void bind_free_rows( void );

 /// whether bind_free_rows() has changed the model of HiGHS
 [[nodiscard]] bool free_rows_bound( void ) const {
  return( ( n_free_slacks > 0 ) || ( ! f_free_ranged.empty() ) );
  }

 /// writes the model of the Block to the file name
 /** Writes the model of HiGHS, in the format of the extension of name;
  * if it has the slack columns of the free rows [see bind_free_rows()],
  * it writes a copy without them, the rows free again, which leaves the
  * model and the solution of HiGHS as they are. */
 void write_model( const std::string & name );

 /// passes q_hessian to HiGHS, the name of the caller going in the error
 void pass_hessian( const char * caller );

 /// changes the costs of the columns idx, adding val to them or setting them
 /** Changes the costs of the columns in idx in one call, the old ones being
  * read from col_cost if add is true. The indices need not be ordered, and
  * a column named twice gets the sum of its values if add is true and the
  * last one otherwise. If add and removal are both true, round a finite
  * result to zero when its magnitude is at most
  * dblObjRemovalTol * max( 1 , abs( old cost ) , abs( summed delta ) ). */
 void change_obj_costs( std::vector< int > & idx ,
                        std::vector< double > & val ,
                        bool add , bool removal = false );

 /// gives HiGHS the names of f_colname and f_rowname, which it then keeps
 void give_names( void );

 /// passes the model of HiGHS to it again whole, as load_problem() does
 /** The interior point of HiGHS (1.15.1 at least) may fail on a model
  * changed in place, when the crossover is imprecise and the simplex
  * cleans the solution up, which it does not on the same model passed
  * whole, and which Highs_clearSolver() does not cure: an LP changed since
  * its last run is so passed again before it goes to the interior point
  * [see guts_of_compute()], which costs a copy of the model rather than a
  * load of the Block. */
 void pass_model_again( void );

 /// the names of the columns and of the rows not given to HiGHS yet
 /** The names that load_problem() has with intUseCustomNames, by index of
  * HiGHS; they follow the deletions of columns and rows (the ones added
  * after the load have none, as in HiGHS), and HiGHS gets them only when a
  * model is written [see write_model()], its only use of them, since each
  * of them costs HiGHS an entry of its hash of the names and a copy at each
  * presolve. */
 std::vector< std::unique_ptr< char[] > > f_colname;
 std::vector< std::unique_ptr< char[] > > f_rowname;

 /// true if HiGHS has the names of the columns and rows of the last load
 bool f_names_given = false;

 /// true if the model has been passed whole since the last solve
 bool f_passed_whole = false;

 /// the columns of the last feasible solution of a MIP, if any
 /** A MIP is solved from scratch [see guts_of_compute()], and the last
  * solution found is given back to HiGHS as its MIP start, unless one is
  * given; HiGHS checks it on the model as it is, and drops it if it is no
  * longer feasible. Emptied by a load, and when columns are deleted. */
 std::vector< double > f_incumbent;

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( HiGHSMILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* HiGHSMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------------ End File HiGHSMILPSolver.h ----------------------*/
/*--------------------------------------------------------------------------*/
