/*--------------------------------------------------------------------------*/
/*--------------------------- File SCIPMILPSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the SCIPMILPSolver class.
 *
 * SCIPMILPSolver derives from MILPSolver and it uses the facilities
 * provided by the base class to implements a general purpose MI-QCQP
 * solver using calls to the ZIB SCIP API.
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
 * \copyright &copy; by Enrico Calandrini, Antonio Frangioni, Niccolo' Iardella
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __SCIPMILPSOLVER_H
 #define __SCIPMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "MILPRelaxationSolver.h"

#include <array>
#include <atomic>
#include <exception>
#include <map>
#include <tuple>
#include <unordered_map>

#include <Eigen/Dense>

#include <scip/scip.h>
#include <objscip/objscip.h>

// Include the proper SCIP parameter mapping
#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( BOOST_PP_CAT( BOOST_PP_CAT( \
         BOOST_PP_CAT( SCIP , SCIP_VERSION_MAJOR ) , SCIP_VERSION_MINOR ) , \
         SCIP_VERSION_PATCH ) , _defs.h ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
class SCIPMILPSolver_CutOff;  // the event handler of the cutoffs

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS SCIPMILPSolver -----------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving MILP problems via SCIP.
/** The SCIPMILPSolver class derives from MILPSolver and extends the
 * base class to solve MILP problems using SCIP.
 *
 * The SCIPMILPSolver can be registered to any kind of Block (assuming that
 * it contains a MILP formulation) and it uses the base class functionalities
 * to build a matricial representation of a MILP problem, then it solves it
 * using SCIP. Moreover, it implements the interface that MILPSolver provides
 * for processing modifications.
 *
 * The main logic is in compute(). This method copies the vectors that
 * decribe the MILP problem into a SCIP environment, it processes the
 * modifications and then solves the problem. get_var_solution() retrieves
 * the values of the variables from SCIP, saves them into the Block
 * variables and evaluates the objective function.
 *
 * Besides the parameters of MILPSolver, the user can include in the
 * configuration all the parameters of SCIP, under their names in SCIP,
 * e.g., limits/time or presolving/maxrounds (see
 * https://www.scipopt.org/doc/html/PARAMETERS.php), a bool, int or long
 * one being an int parameter of SMS++ and a real one a double. The
 * parameters of Solver that SCIP has a counterpart of are mapped onto it:
 *
 * - intMaxIter    = limits/nodes, the nodes of the branch-and-bound, hence
 *                   of no effect on an LP
 * - intMaxSol     = limits/solutions, which stops the search once that many
 *                   feasible solutions have been found
 * - intLogVerb    = display/verblevel (0 to 5)
 * - dblMaxTime    = limits/time
 * - dblRelAcc     = limits/gap, the relative gap
 *                   \f$ | ub - lb | / \min\{ | ub | , | lb | \} \f$ at
 *                   which SCIP stops, as the MIP gap of the other back-ends
 * - dblAbsAcc     = limits/absgap, the absolute gap at which SCIP stops
 * - dblFAccSol    = numerics/feastol, the feasibility tolerance of the rows,
 *                   of the bounds and of the integrality
 * - intReoptimize = reoptimization/enable, whose default is 1 here [see
 *                   below]
 *
 * each value of the double ones out of the range of its SCIP parameter being
 * taken as the nearest end of the range (e.g., an infinite dblAbsAcc as the
 * largest absgap), while the int ones are passed as they are; intMaxThread,
 * dblIntFeasTol (SCIP has a single feasibility tolerance, see dblFAccSol),
 * dblRAccSol and dblAAccSol (SCIP has no pool of solutions selected by their
 * gap) are ignored, while dblUpCutOff and dblLwCutOff stop a MIP solve from
 * the callback as soon as the bound or the incumbent of the search reaches
 * them, and are not checked on an LP.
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
 * With intReoptimize (MILPSolver::intReoptimize) the reoptimization of SCIP
 * [G. Gamrath, B. Hiller and J. Witzig, "Reoptimization techniques for MIP
 * solvers", SEA 2015, LNCS 9125, doi:10.1007/978-3-319-20086-6_14] keeps
 * the search of a MIP from a compute() to the next: after a solve the
 * presolved problem and the open and pruned nodes of the tree stay in SCIP,
 * a new linear Objective is given by SCIPchgReoptObjective(), and a
 * restriction is a new row of the presolved problem, \f$ l \leq x_j \leq
 * u \f$ for the bounds of a column (the fixing of a Variable included) or
 * the row itself with its new sides, since the global bounds of the columns
 * are those of the first solve in all the following ones (SCIP gives each
 * run back only the rows of the first one, and such a row that a run
 * deletes as redundant is added again before the next); the next solve
 * starts from the leaves of the tree of the previous one. Any other
 * Modification [see MILPSolver::restricts_only()] loads the problem again
 * (SCIPfreeProb() and a new problem: a problem whose transformed form is
 * freed would keep the reoptimization data of the old one). Reoptimization
 * is enabled when the problem is loaded, and only for a MIP solved as such
 * with a linear Objective, linear rows and no lazy constraints; it switches
 * off the dual reductions, the restarts and the multi-aggregation of the
 * presolve also on the first solve. With it a full MIP start is given to the
 * transformed problem before the solve [see add_mip_starts()], a partial
 * one has the problem loaded again first, and the written problem [see
 * MILPSolver::strOutputFile] is the transformed one once a solve has been
 * kept. The other reoptimization/ parameters of SCIP can be set by name.
 *
 * SCIP has no quadratic objective: min c' x + x' Q x is solved as min c' x
 * + z with the nonlinear constraint z >= x' Q x, which SCIP enforces by
 * gradient cuts at the solutions of its LP relaxation if it knows that the
 * constraint is convex. With no LAPACK SCIP proves convex a separable Q,
 * not a non-separable one, whose products it takes for nonconvex terms
 * and branches on (spatial branch-and-bound), and where some variables are
 * unbounded its LP relaxation is unbounded until it has the right cuts, so
 * that SCIP, which has no point at which to make them, branches on the
 * unbounded variables with no end. Hence, when Q is positive semidefinite
 * (negative in a maximization):
 *
 * - a non-separable Q on at most QObjCutMaxVars variables is given to
 *   SCIP as the sum of squares z >= sum_k l_k ( u_k' x )^2 of its
 *   eigenvalues l_k > 0 and eigenvectors u_k, which SCIP proves convex
 *   (the powers of sums are not expanded, expr/pow/expandmaxexponent
 *   being set to 1), in place of z >= x' Q x;
 *
 * - SCIP is also given the gradient cuts z >= 2 p' Q x - p' Q p at the
 *   point x0 = - Q^+ c / 2 where c' x + x' Q x is least on the range of Q
 *   and at x0 +- s u / sqrt( l ) for each eigenvalue l > 0 of Q, its
 *   eigenvector u (of a diagonal Q, those of the variables with an
 *   infinite bound only) and s in QObjCutScales: with them c' x + z is
 *   bounded below, the LP relaxation of a problem whose kernel directions
 *   are bounded by the rows only in combination with the others is
 *   bounded, the cuts far from x0 having steep slopes, and the cuts of
 *   SCIP are made at points close to the optimum.
 *
 * Both are made again before a solve after the Objective has changed; a
 * non-separable Q on more variables gets neither. SCIP (9.2.1) does not
 * find an unbounded convex QP unbounded: it stops at the time limit with
 * the lower bound - inf. Of course, the gradient cuts are an outer
 * approximation that SCIP refines node by node, while a QP solver bounds
 * each node by its QP relaxation: on MIQPs with some 30 variables, half
 * of them integer or more, SCIP may stop at the time limit with a gap of
 * a few percent where GUROBI and CPLEX need less than a second.
 *
 * SCIP is described in T. Achterberg, "Constraint integer programming",
 * PhD thesis, TU Berlin, 2007, doi:10.14279/depositonce-1634, and its
 * current version in S. Bolusani et al., "The SCIP Optimization Suite
 * 9.0", arXiv:2402.17702, 2024. */

class SCIPMILPSolver : public MILPRelaxationSolver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the most variables of a non-separable Q given as a sum of squares
 /** The sum of squares and the cuts of a non-separable Q need the
  * eigenvalues of its dense matrix on the variables it has, which cost the
  * cube of their number [see the class]; a separable one needs none. */
 static constexpr int QObjCutMaxVars = 1000;

 /// the distances from x0 of the gradient cuts of a quadratic objective
 /** Each eigenvalue l > 0 of Q, with eigenvector u, gives the gradient cuts
  * at x0 +- s u / sqrt( l ) for each s here, where the objective exceeds
  * its value at x0 by s^2 [see the class]; farther cuts (s = 1000) make
  * the sub-SCIP of the heuristic RINS of SCIP 9.2.1 fail on some MIQPs,
  * pushing a bound of a variable to infinity. */
 static constexpr std::array< double , 2 > QObjCutScales = { 1 , 30 };

 /// Types of integer parameters
 enum int_par_type_SCPS {
  // note: intCutSepPar has moved to MILPSolver base (enum int_par_type_MILP)
  /// whether the dual solution of a continuous problem is asked for
  /**< SCIP gives the dual values of an LP only if what it solves is the LP
   * itself, not a presolved or a reduced one: has_dual_solution() throws
   * std::runtime_error unless this parameter is nonzero (after a MIP
   * solved as such, which has no duals, it returns false). Setting it to a
   * nonzero value also switches off in SCIP the presolve (presolving
   * emphasis off), the propagation (propagating/maxroundsroot and
   * propagating/maxrounds 0), the primal heuristics (heuristics emphasis
   * off), the dual reductions (misc/allowstrongdualreds and
   * misc/allowweakdualreds false) and the solutions kept from the previous
   * solve (limits/maxorigsol 0); setting it back to 0 gives all of them
   * their defaults in SCIP, while setting it to 0 when it is 0 changes
   * nothing in SCIP. The default is 0. */
  intComputeDuals = intLastAlgParMRS ,
  /// First SCIP int/long parameter
  intFirstSCIPPar ,
  /// First allowed new int parameter for derived classes
  intLastAlgParSCPS = intFirstSCIPPar + SCIP_NUM_INT_PARS
  };

 /// Types of double parameters
 enum dbl_par_type_SCPS {
  /// First SCIP double parameter
  dblFirstSCIPPar = dblLastAlgParMRS ,
  /// First allowed new double parameter for derived classes
  dblLastAlgParSCPS = dblFirstSCIPPar + SCIP_NUM_DBL_PARS
  };

 /// Types of string parameters
 enum str_par_type_SCPS {
  /// First SCIP string parameter
  strFirstSCIPPar = strLastAlgParMRS ,
  /// First allowed new string parameter for derived classes
  strLastAlgParSCPS = strFirstSCIPPar + SCIP_NUM_STR_PARS
  };

 /// enum for vector-of-int parameters
 enum vint_par_type_SCPS {
  /// indices of separation Configurations in the "Configuration DB"
  vintCutSepCfgInd = vintLastAlgParMILP ,
  /// first allowed new vector-of-iint parameter for derived classes
  vintLastAlgParCPXS
  };

 /// enum for vector-of-string parameters
 enum cstr_par_type_SCPS {
 /// filenames to define the "Configuration DB"
  vstrConfigDBFName = vstrLastAlgParMILP ,
  /// first allowed new vector-of-string parameter for derived classes
  vstrLastAlgParCPXS
  };

/*--------------------------------------------------------------------------*/
 // "importing" a few types from Block

 using Subset = Block::Subset;
 
 using c_Subset = Block::c_Subset;

 using Range = Block::Range;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

 SCIPMILPSolver();

 ~SCIPMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Methods derived from base classes
 *  @{ */

 // note: the public compute() entry point is inherited from MILPSolver;
 // SCIPMILPSolver implements only the SCIP-specific solve in
 // guts_of_compute() below (protected)

 /// returns a valid lower bound on the optimal objective function value
 OFValue get_lb( void ) override;

 /// returns a valid upper bound on the optimal objective function value
 OFValue get_ub( void ) override;

 /// returns the value of the current solution, if any
 OFValue get_var_value( void ) override;

 /// tells whether a solution is available
 bool has_var_solution( void ) override;

 /// tells whether the current solution is feasible
 bool is_var_feasible( void ) override;

 /// writes the current solution in the Block
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the primal solution of the last compute(), by column [see
 /// MILPSolver::get_col_solution()]
 void get_col_solution( std::vector< double > & x ) override;

 /// writes a given solution vector in the Block
 /** Implementation of get_var_solution(9 taking the values of the solution
  * to be written in the Block out of a std::vector< double > at least as
  * long as there are columns (no checks performed). */
 void get_var_solution( const std::vector< double > & x );

  /// tells whether an unbounded direction is available
  bool has_var_direction( void ) override;

  /// writes the current unbounded direction in the Block
  void get_var_direction( Configuration * dirc = nullptr ) override;

 /// tells whether a dual solution is available
 /** False after a MIP solved as such; otherwise, it throws
  * std::runtime_error if intComputeDuals is 0 [see intComputeDuals]. */
 bool has_dual_solution( void ) override;

 /// tells whether the current dual solution is feasible
 bool is_dual_feasible( void ) override;

 /// writes the current dual solution in the Block
 /** As has_dual_solution(), it throws std::runtime_error if
  * intComputeDuals is 0, since the duals that SCIP has are then those of a
  * presolved or reduced problem; it throws std::logic_error if SCIP says
  * that no dual solution is available, rather than writing in the Block
  * the duals of the last LP that SCIP has solved. */
 void get_dual_solution( Configuration * solc = nullptr ) override;

 /// tells whether a dual unbounded direction is available
 bool has_dual_direction( void ) override;

 /// writes the current dual unbounded direction in the Block
 void get_dual_direction( Configuration * dirc = nullptr ) override;

 /// writes the LP on the specified file
 void write_lp( const std::string & filename ) override;

 /// returns the number of nodes used to solve a MIP
 [[nodiscard]] int get_nodes( void ) const override;

 /// clears the SCIP environment and the matrix representation
 void clear_problem( unsigned int what ) override;

 /// loads the problem into SCIP
 void load_problem( void ) override;

 // get the right Configuration for ci = 0, 1, 2
 Configuration * get_cfg( Index ci ) const;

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
			  std::vector< double > & lhs );

 /* From within the class SCIPMILPSolver_Conhdlr it is not possible to set
  * some protected field of the class useful to avoid collision between threads
  * when performing separation. Thus, the two following public functions allows
  * us to obtain this results from external class. */
  
 void set_f_cb_mutex( void );

 void unset_f_cb_mutex( void );

 /// keeps the exception being handled, which must not cross SCIP
 /** Called inside the catch of a callback of SCIP (the constraint handler
  * of the separation, the event handler of the cutoffs), whose exception
  * would otherwise go through the C code of SCIP: the first one is kept,
  * SCIP is interrupted, and compute() throws it again once SCIPsolve() has
  * returned. */
 void keep_cb_exception( void ) noexcept;

 /// true if a callback has kept an exception [see keep_cb_exception()]
 bool cb_failed( void ) const noexcept {
  return( f_cb_failed.load( std::memory_order_acquire ) );
  }

 /// the SCIP variables of the columns, in their order
 const std::vector< SCIP_VAR * > & get_SCIP_var( void ) const {
  return( vars );
  }

  /** 
 * Adds multiple MIP starts to a MIP problem. This function allows the solver 
 * to receive multiple sets of starting values by providing vectors of variable
 * indices and corresponding values for each start.
 * 
 * NOTE: Partial solutions are allowed. In such cases, the solver will attempt 
 * to infer values for the unspecified variables.
 *
 * A start given after a solve is for the next one, the transformed problem
 * being freed. Throws std::runtime_error with intComputeDuals, whose
 * settings keep SCIP from storing solutions [see set_par()].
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
 *  @{ */

 using MILPRelaxationSolver::set_par;  // restore the hidden overloaded methods
 using MILPRelaxationSolver::get_int_par;
 using MILPRelaxationSolver::get_dbl_par;
 using MILPRelaxationSolver::get_str_par;
 using MILPRelaxationSolver::get_vint_par;
 using MILPRelaxationSolver::get_vstr_par;

 /// sets an integer parameter with the given value
 /** Set the "int" parameters specific of SCIPMILPSolver, together with the
  * parameters of MILPSolver that SCIPMILPSolver actually "listens to" and all
  * parameters supported by SCIP:
  *
  * - intCutSepPar [0]: coded bit-wise, indicate if and when separation of
  *                     either user cuts or lazy constraints is performed:
  *
  *   bit 0 : 1 (+1) if separation of user cuts is performed at the root
  *           node only
  *
  *   bit 1 : 1 (+2) if separation of user cuts is performed at every other
  *           node except the root one
  *
  *   bit 2 : 1 (+4) if separation of lazy constraints is performed each time
  *           a feasible solution is generated
  *
  *   the higher bits are not read; the separation is done by a constraint
  *   handler of SCIP, which separates the LP solutions of the nodes (bits
  *   0-1) and checks and enforces the feasible ones (bit 2).
  *
  *   See vintCutSepCfgInd for properly setting Configurations for the
  *   corresponding calls to generate_dynamic_constraint().
  *
  * - intComputeDuals [0]: see the enum. */

 void set_par( idx_type par , int value ) override;

 /// sets a double parameter with the given value
 void set_par( idx_type par , double value ) override;

 /// sets a string parameter with the given value
 void set_par( idx_type par , std::string && value ) override;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets a vector-of-int parameter with the given value
 /** Set the vector-of-int parameters specific of SCIPMILPSolver (note that
  * SCIP itself does not have any):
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
 /** Set the vector-of-string parameters specific of SCIPMILPSolver (note that
  * SCIP itself does not have any):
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

 /// gets the number of integer parameters
 [[nodiscard]] idx_type get_num_int_par( void ) const override;

 /// gets the number of double parameters
 [[nodiscard]] idx_type get_num_dbl_par( void ) const override;

 /// gets the number of string parameters
 [[nodiscard]] idx_type get_num_str_par( void ) const override;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of vector-of-int parameters
 [[nodiscard]] idx_type get_num_vint_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of vector-of-string parameters
 [[nodiscard]] idx_type get_num_vstr_par( void ) const override;

 /// gets the default value of the specified integer parameter
 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 /// gets the default value of the specified double parameter
 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 /** Gets the default value of the specified string parameter
  * @note
  * Due to a limit in the implementation, the string referenced by
  * the return value is *overwritten* each time the method is called with
  * par as a SCIP parameter. */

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

 /// gets the value of the specified integer parameter
 [[nodiscard]] int get_int_par( idx_type par ) const override;

 /// gets the value of the specified double parameter
 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 /** Gets the value of the specified string parameter
  * @note
  * Due to a limit in the implementation, the string referenced by
  * the return value is *overwritten* each time the method is called with
  * par as a SCIP parameter. */
 
 [[nodiscard]] const std::string & get_str_par( idx_type par ) const override;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value of the specified vector-of-int parameter
 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override;
 
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value of the specified vector-of-string parameter
 [[nodiscard]] const std::vector< std::string > & get_vstr_par( idx_type par )
  const override;

 /// returns the index of the int parameter with the specified name
 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 /// returns the name of the int parameter with the specified index
 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 /// returns the index of the double parameter with the specified name
 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 /// returns the name of the double parameter with the specified index
 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

 /// returns the index of the string parameter with the specified name
 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 /// returns the name of the string parameter with the specified index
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

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// SCIP back-end solve, called by MILPSolver::compute()
 /** Performs the actual SCIP optimisation. Locking, Modification
  * processing and the LP cut-separation loop (intRelaxIntVars == 2) are
  * all handled by MILPSolver::compute(). */

 int guts_of_compute( void ) override;

 /// the quadratic rows are taken, and added and removed in place
 /** A quadratic row is a quadratic nonlinear constraint of SCIP, one entry
  * of cons as any row, and adding or removing one, or a row or a column
  * while there are some, changes nothing else; the convexity of the
  * problem is checked again at the next solve [see set_assume_convex()]. */

 bool takes_quad_rows( void ) const override { return( true ); }

 /// whether the constraint of SCIP of row \p i is a linear one
 /** That of a quadratic row is a nonlinear one, unless its quadratic part is
  * empty; only a linear one has the values of SCIPgetDualfarkasLinear(). */

 [[nodiscard]] bool is_linear_cons( int i ) const;

/*--------------------------------------------------------------------------*/
 /// gives the back-end the limit out of the estimate of the optimal value
 /** The limit [see MILPSolver::set_objective_limit()] becomes the objective
  * limit of SCIP, without the constant of the objective, which SCIP lacks;
  * since SCIP can only make it tighter once the problem is transformed, the
  * transformed problem is freed first, and the previous limit is given back
  * at the next solve [see f_objlimit_reset]. Returns false if a limit is set
  * already that is not weaker. */

 bool set_objective_limit( double limit ) override;

 /// gives back the limit that set_objective_limit() has changed
 void reset_objective_limit( void ) override;

/*--------------------------------------------------------------------------*/
 /// whether SCIP keeps the search of a solve [see intReoptimize]
 /** True if reoptimization is enabled for the problem loaded and SCIP has
  * started a run of it: the next compute() is then a new run on the same
  * presolved problem, which only the changes of the Objective and the
  * restrictions keep [see MILPSolver::restricts_only()]. */

 [[nodiscard]] bool keeps_search( void ) const override;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 bool f_callback_set;  // true if the callback has been set

 // note: CutSepPar is now an inherited member of MILPSolver base

  /** integer parameter used to understand if SCIP needs to compute dual
   *  values. In this case, all the other algorithms that run before SCIP
   *  calls the LP solver, i.e., presolving, propagation, and heuristics
   *  should be disabled.  */
 int ComputeDuals;

 /// the solution of the last solve, kept by free_workspace()
 /**< Valid from the end of the solve that free_workspace() follows to the
  * start of the next one: the problem has no transformed form, hence no
  * solution, after it, and it only changes within compute(), before the
  * solve [see MILPSolver::process_modifications()]. */
 struct KeptSolution {
  bool valid = false;
  SCIP_STATUS status = SCIP_STATUS_UNKNOWN;  ///< SCIPgetStatus()
  double primalbound = 0;          ///< SCIPgetPrimalbound()
  double dualbound = 0;            ///< SCIPgetDualbound()
  long long nodes = 0;             ///< SCIPgetNTotalNodes()
  bool has_sol = false;            ///< whether there was a best solution
  std::vector< double > x;         ///< its values
  bool dual_available = false;     ///< SCIPisDualSolAvailable()
  bool has_duals = false;          ///< whether the two below were read
  std::vector< double > pi;        ///< SCIPgetDualSolVal() of each row
  std::vector< double > dj;        ///< SCIPgetVarRedcost() of each column
  };
 KeptSolution f_kept;

 /// keeps the solution, and frees the transformed problem
 /** Called after each solve of an LP ending optimal: the solution, and the
  * duals if they are available, are kept, and the transformed problem is
  * freed, with the LP and the rest of what SCIP keeps after a solve (as
  * much as the problem itself). The next solve, which in SCIP starts from
  * scratch after any change to the problem, does not need it. */

 void free_workspace( void );

 /** vector containing the indices of the Configuration for the various
  * user cuts / lazy constraints separations in the "Configuration DB" */
 std::vector< int > CutSepCfgInd;

 /** vector containing the filenames used to load of the Configuration of
  * the "Configuration DB" */
 std::vector< std::string > ConfigDBFName;

 /// the "Configuration DB" istself
 std::vector< Configuration * > v_ConfigDB;

 /// the mutex to ensure that SCIP threads do not overstep in the callback
 std::mutex f_callback_mutex;

 /// true if set_f_cb_mutex() has lock()-ed the Block, for unset_f_cb_mutex()
 bool f_cb_block_locked = false;

 std::atomic< bool > f_cb_failed{ false };
 ///< true if a callback has caught an exception, kept in f_cb_exception

 std::exception_ptr f_cb_exception;
 ///< the first exception caught by a callback, thrown again by compute()

 /// SCIP environment
 SCIP * scip{};

 std::vector< SCIP_VAR * > vars;   ///< SCIP variables
 std::vector< SCIP_CONS * > cons;  ///< SCIP constraints

 /* Nonlinear objective functions are not supported by SCIP and must be 
  * modeled as constraint function. Thus, a problem like min xQx is
  * reformulated into min z  s.t. z >= xQx.
  * To map these new structures with the original model, we keep track 
  * of the generated auxiliary constraint and variable. 
  *
  * NOTE: to modify a quadratic coefficient, in SCIP it is sufficient to
  * access the vector of coefficients returned by SCIPgetCoefsExprSum()
  * and change the element in the right position, which qobj_pos gives for
  * each term x_i x_j by the pair of the SCIP variables. A term stays in
  * the expression, with coefficient 0 if need be, and the expression
  * keeps its variables captured, so that the positions and the pointers
  * stay valid while columns come and go. */

 /// SCIP auxiliary variables for QPs
 SCIP_VAR * obj_aux_var;
 /// SCIP auxiliary constraints for QPs
 SCIP_CONS * obj_aux_con;

 /// hash of a pair of SCIP variables
 struct QTermHash {
  std::size_t operator()( const std::pair< SCIP_VAR * , SCIP_VAR * > & p )
   const {
   const auto h = std::hash< SCIP_VAR * >()( p.first );
   return( h ^ ( std::hash< SCIP_VAR * >()( p.second ) +
                 0x9e3779b97f4a7c15ULL + ( h << 6 ) + ( h >> 2 ) ) );
   }
  };

 /// position of the term x_i x_j in the sum of obj_aux_con
 std::unordered_map< std::pair< SCIP_VAR * , SCIP_VAR * > , int ,
                     QTermHash > qobj_pos;

 /// true if the objective has changed since SCIP was told whether the
 /// problem is convex, which is then done before the next solve
 bool f_check_convex{};

 /// the linear constraints that bound the objective [see the class]
 std::vector< SCIP_CONS * > obj_cut_cons;

 /// obj_aux_con as a sum of squares, in its place [see QObjCutMaxVars]
 SCIP_CONS * obj_eig_con{};

 double UpCutOff;  ///< externally set upper cutoff to terminate
 double LwCutOff;  ///< externally set lower cutoff to terminate

 /// whether the cutoffs stop the current solve, i.e., that of a MIP
 bool f_cutoff_on;

 /// the objective limit before set_objective_limit()
 double f_saved_objlimit = 0;

 /// whether f_saved_objlimit is to be given back before the next solve
 bool f_objlimit_reset = false;

 /// whether reoptimization is enabled for the problem loaded
 bool f_reopt_on = false;

 /// the linear Objective with the search kept, given to SCIP by
 /// SCIPchgReoptObjective(); empty until first changed after a load
 std::vector< double > f_reopt_obj;

 /// whether f_reopt_obj is still to be given to SCIP
 bool f_reopt_obj_dirty = false;

 /// the bounds of the columns restricted with the search kept, by index
 std::unordered_map< int , std::array< double , 2 > > f_reopt_bounds;

 /// the sides of the rows restricted with the search kept, by index
 std::unordered_map< int , std::array< double , 2 > > f_reopt_sides;

 /// a row added to the presolved problem with the search kept
 /** SCIP gives each run back the constraints of the first one only, and
  * deletes the others when they are redundant in a run: the row, captured,
  * is added again when SCIP has deleted it [see renew_reopt_rows()]. */
 struct ReoptRow {
  SCIP_CONS * con;               ///< the constraint in SCIP, captured
  std::vector< SCIP_VAR * > var; ///< its columns
  std::vector< double > val;     ///< its coefficients
  double lhs;                    ///< its left-hand side
  double rhs;                    ///< its right-hand side
  int idx;                       ///< its index in cons, or -1
  };

 /// the rows added to the presolved problem with the search kept
 std::vector< ReoptRow > f_reopt_rows;

 /// the MIP starts not yet given to SCIP, which reoptimization takes
 /// only on the transformed problem [see add_mip_starts()]
 std::vector< std::vector< int > > f_start_idx;

 /// the values of f_start_idx
 std::vector< std::vector< double > > f_start_val;

 /// whether reoptimization is to be enabled for the problem as it is
 /** True if intReoptimize is set and the problem is a MIP solved as such
  * with linear rows, no cone, no lazy constraints and, if \p qobj is
  * false, a linear Objective. */
 [[nodiscard]] bool reopt_wanted( bool qobj ) const;

 /// enables or disables reoptimization as reopt_wanted() says
 /** Done at once if SCIP has not started a run of the problem, which is
  * then freed of its transformed form; otherwise f_reset is set, and the
  * problem is loaded again. */
 void sync_reopt( void );

 /// gets out of a run stopped in the presolve, before the problem is freed
 /** With reoptimization, SCIPfreeTransform() of such a run leaves the
  * plugins of SCIP initialized, so that the next problem cannot be
  * solved; SCIPfreeSolve() is called first. */
 void leave_presolve( void );

 /// brings SCIP to SCIP_STAGE_PRESOLVED, keeping the search
 /** Returns false, with f_reset set, if SCIP cannot get there. */
 bool release_search( void );

 /// restricts column \p j to [ \p l , \p u ] with the search kept
 /** By a new row of the presolved problem; f_reset is set if \p l or \p
  * u is looser than the bound SCIP has. */
 void restrict_column( int j , double l , double u );

 /// restricts row \p i to [ \p l , \p u ] with the search kept
 /** By a copy of the row with the new sides; f_reset is set if a side is
  * looser than the one SCIP has, or if the row is not a linear one. */
 void restrict_row( int i , double l , double u );

 /// fills f_reopt_obj with the costs of the columns, if empty
 void fill_reopt_objective( void );

 /// gives SCIP f_reopt_obj, if it has changed
 void flush_reopt_objective( void );

 /// loads the problem again if f_reset is set
 /** For a restart asked outside MILPSolver::process_modifications(), e.g.
  * while the costs are written in the solver only [see
  * MILPSolver::write_obj_coefs()], which are given back to the new problem
  * as the Modification of the queue are dropped. */
 void restart_if_pending( void );

 /// gives SCIP the MIP starts of f_start_idx
 void add_pending_starts( void );

 /// adds to the presolved problem a linear row, kept in f_reopt_rows
 /** The row has columns \p var, coefficients \p val and sides \p lhs and
  * \p rhs; \p idx is its index in cons, -1 if it is not there. Returns
  * the constraint, which f_reopt_rows holds. */
 SCIP_CONS * add_reopt_row( const char * name ,
                            std::vector< SCIP_VAR * > && var ,
                            std::vector< double > && val ,
                            double lhs , double rhs , int idx );

 /// adds again the rows of f_reopt_rows that SCIP has deleted
 void renew_reopt_rows( void );

 /// releases the rows of f_reopt_rows, before the problem is freed
 void drop_reopt_rows( void );

 /// whether the bounds of SCIP have reached a cutoff
 /** True if the cutoffs stop the current solve [see f_cutoff_on] and either
  * the lower bound on the optimal value is at least dblUpCutOff or the
  * upper bound is at most dblLwCutOff, both with the constant of the
  * objective [see dblUpCutOff and dblLwCutOff in Solver.h]; the event
  * handler SCIPMILPSolver_CutOff then interrupts SCIP. The incumbent is
  * sol if it is given, the new one that SCIP has not yet taken for its
  * primal bound, and the best solution of SCIP otherwise. */
 bool cutoff_reached( SCIP_SOL * sol = nullptr );

 /// gives the bounds of SCIP to the handlers of eProgress
 /** The incumbent is \p sol as in cutoff_reached(), the nodes those of
  * SCIP so far [see MILPSolver::progress()]. */
 void scip_progress( SCIP_SOL * sol = nullptr );

 friend class SCIPMILPSolver_CutOff;

/*--------------------------------------------------------------------------*/
/*------------------- PROTECTED METHODS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Get variable bounds for the problem
  *
  * The following two methods retrieve the upper and lower bound for the
  * given variable considering both the Variable bounds and all the active
  * OneVarConstraints active for that Variable.
  * @{ */

 /// gets the LB fot the given variable in the problem
 double get_problem_lb( const ColVariable & var ) const override;

 /// gets the UB fot the given variable in the problem
 double get_problem_ub( const ColVariable & var ) const override;

 /// gets both bounds for the given variable in the problem
 std::array< double , 2 > get_problem_bounds( const ColVariable & var )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS FOR MODIFYING THE PROBLEM -------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for modifying the constructed SCIP problem
 *  @{ */

 /// handles a variable modification
 void var_modification( const VariableMod * mod ) override;

 /// handles an objective modification
 void objective_modification( const ObjectiveMod * mod ) override;

 /// handles a constraint modification
 void const_modification( const ConstraintMod * mod ) override;

 /// handles a bound modification
 void bound_modification( const OneVarConstraintMod * mod ) override;

 /// writes the bounds of the column of \p var in the solver only
 bool write_col_bounds( const ColVariable & var ) override;

 bool can_write_col_bounds( void ) override { return( true ); }

 /// the costs are written in the solver by SCIPchgVarObj() [see
 /// set_linear_objective()]
 bool can_write_obj_coefs( void ) override { return( true ); }

 /// the reserved rows and columns are written by SCIPchgCoefLinear(),
 /// SCIPchgRhsLinear() and SCIPchgVarUb() in the original problem [see
 /// MILPSolver::reserved_slots()]
 bool can_write_reserved_slots( void ) override { return( true ); }

 void set_reserved_coefs( const std::vector< int > & rows ,
			  const std::vector< int > & cols ,
			  const std::vector< double > & vals ) override;

 void set_reserved_rhs( const std::vector< int > & rows ,
			const std::vector< double > & rhs ) override;

 void set_reserved_col_bounds( const std::vector< int > & cols ,
			       const std::vector< double > & lb ,
			       const std::vector< double > & ub ) override;

 /// handles a function modification applied to the objective
 void objective_function_modification( const FunctionMod * mod ) override;

 /// handles a function modification applied to a constraint
 void constraint_function_modification( const FunctionMod * mod ) override;

 /// handles a function vars modification to the objective
 void objective_fvars_modification( const FunctionModVars * mod ) override;

 /// handles a function vars modification to a constraint
 void constraint_fvars_modification( const FunctionModVars * mod ) override;

 /// handles a dynamic modification
 // no point in defining it, just calls the base class method
 // void dynamic_modification( const BlockModAD * mod ) override;

 /// changes the linear coefficients of the Objective in place
 void set_linear_objective( const std::vector< double > & obj ) override;

 /// changes the diagonal of the quadratic Objective in place
 void set_quadratic_objective( const std::vector< int > & cols ,
                               const std::vector< double > & vals ) override;

 /// changes coefficients of the linear rows in place
 void set_matrix_coefficients(
	    const std::vector< const FRowConstraint * > & rows ,
	    const std::vector< int > & cols ,
	    const std::vector< double > & vals ) override;

 /// adds a single new dynamic constraint
 void add_dynamic_constraint( const FRowConstraint * con ) override;

 /// adds several dynamic constraints, registered at once
 void add_dynamic_constraints(
               const std::vector< const FRowConstraint * > & rows ) override;

 /// adds a single new dynamic bound
 void add_dynamic_bound( const OneVarConstraint * con ) override;

 /// adds a single new dynamic variable
 void add_dynamic_variable( const ColVariable * var ) override;

 /// adds several dynamic variables, registered at once
 void add_dynamic_variables(
                  const std::vector< const ColVariable * > & cols ) override;

 /// removes a single dynamic constraint
 void remove_dynamic_constraint( const FRowConstraint * con ) override;

 /// removes several dynamic constraints, compacting cons once
 void remove_dynamic_constraints(
               const std::vector< const FRowConstraint * > & rows ) override;

 /// removes a single dynamic variable
 void remove_dynamic_variable( const ColVariable * var ) override;

 /// removes several dynamic variables, compacting vars once
 void remove_dynamic_variables(
                  const std::vector< const ColVariable * > & cols ) override;

 /// removes a single dynamic bound
 void remove_dynamic_bound( const OneVarConstraint * con ) override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- PRIVATE FIELDS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:
 
/*--------------------------------------------------------------------------*/
 /** @name Handling of SCIP parameters
 *
 * The following maps are used to keep a relationship between SMS++ parameter
 * system and SCIP parameters. This allows us to use SCIP parameters
 * (See https://www.scipopt.org/doc/html/PARAMETERS.php) as they were SMS++
 * parameters with the same names, for example in configuration files.
 *
 * Bool, int and long SCIP parameters are handled as SMS++ int parameters.
 * Real SCIP parameters are handled as SMS++ double parameters.
 * Char and string SCIP parameters are handled as SMS++ string parameters.
 * @{ */

 const static std::array< std::string , SCIP_NUM_INT_PARS >
  SMSpp_to_SCIP_int_pars;

 const static std::array< std::string , SCIP_NUM_DBL_PARS >
  SMSpp_to_SCIP_dbl_pars;
 
 const static std::array< std::string , SCIP_NUM_STR_PARS >
  SMSpp_to_SCIP_str_pars;

 const static std::array< std::pair< std::string , int > , SCIP_NUM_INT_PARS >
  SCIP_to_SMSpp_int_pars;

 const static std::array< std::pair< std::string , int > , SCIP_NUM_DBL_PARS >
  SCIP_to_SMSpp_dbl_pars;

 const static std::array< std::pair< std::string , int > , SCIP_NUM_STR_PARS >
  SCIP_to_SMSpp_str_pars;

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

/** Create the structures used to provide the quadratic matrix for the
 * constraint of index row to SCIP. */
 void generate_qcon_matrix( std::vector< SCIP_VAR * > & qidx1 ,
			  std::vector< SCIP_VAR * > & qidx2 ,
			  std::vector< double > & qcoeff ,
           Index row );

/** Create the structures used to provide the linear part of a quadratic 
 * constraint of index row to SCIP. */
void generate_qcon_lincoeff( std::vector< SCIP_VAR * > & lidx ,
			  std::vector< double > & lcoeff ,
           Index row );

/** Create the structures used to provide the quadratic objective matrix
 *  to SCIP (during the load() method ). */
 void generate_qobj_matrix( std::vector< SCIP_VAR * > & qidx1 ,
			  std::vector< SCIP_VAR * > & qidx2 ,
			  std::vector< double > & qcoeff );

/** Create the structures used to provide the quadratic objective matrix
 *  to SCIP (following some modifications): the term qidx1[ k ] qidx2[ k ]
 *  with coefficient qcoeff[ k ] in the sum of obj_aux_con. */
 void create_new_qobj( std::vector< SCIP_VAR * > & qidx1 ,
			  std::vector< SCIP_VAR * > & qidx2 ,
			  std::vector< double > & qcoeff );

/** Changes the coefficient of the term v1 v2 in the sum of obj_aux_con,
 *  adding c to it if delta, setting it to c otherwise; a missing term is
 *  appended, and obj_aux_con created, only if c is not 0. f_check_convex
 *  is set if the coefficient changes. */
 void chg_qobj_coef( SCIP_VAR * v1 , SCIP_VAR * v2 , double c ,
                     bool delta );

/** Tells SCIP whether the problem is convex (constraints/nonlinear/
 *  assumeconvex), i.e., whether the only nonlinear constraint is the
 *  auxiliary one of a quadratic objective and it is convex [see
 *  f_check_convex], and if it is gives it obj_cut_cons and obj_eig_con
 *  [see the class]. */
 void set_assume_convex( void );

/** Gives SCIP obj_cut_cons, and obj_eig_con if M is not diagonal, for the
 *  convex quadratic objective whose quadratic part has the entries terms,
 *  ( i , j , M_ij ) with M positive semidefinite, on the variables of pos,
 *  each with its index in M, separable if M is diagonal; tol is the least
 *  positive eigenvalue of M [see the class]. */
 void make_qobj_cut(
		const std::vector< std::tuple< int , int , double > > & terms ,
		const std::map< SCIP_VAR * , int > & pos , bool separable ,
		double tol );

/** Gives SCIP obj_eig_con, the sum of squares of the eigen-decomposition
 *  es of M on the variables var, and takes obj_aux_con out of the problem;
 *  s is 1 in a minimization and -1 in a maximization [see the class]. */
 void make_qobj_eig(
		const Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd > & es ,
		const std::vector< SCIP_VAR * > & var , double s );

/** Takes obj_cut_cons and obj_eig_con out of the problem, and puts back
 *  obj_aux_con if obj_eig_con was in its place. */
 void drop_qobj_cons( void );

/** Puts obj_aux_con in the problem, or takes it out keeping it as the
 *  record of the quadratic objective. */
 void set_aux_con_active( bool active );

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR ADDING A CALLBACK ---------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for add a new constraint which will eventually be 
 *  enforced or separated producing new cuts or lazy constraints.
 *  @{ */

/** creates and captures a constraint handler which will be used as a 
  * separator. */
 SCIP_RETCODE SCIPcreateSCIPMILPSolver_cb(
   SCIP*        scip,               /**< SCIP data structure */
   SCIP_CONS**  cons,               /**< pointer to hold the created 
                                         constraint */
   const char*  name,               /**< name of constraint */
   const char*  Conhdlr_name,       /**< name of constraint handler */
   std::vector< SCIP_VAR * > vars,  /**< SCIP vars */
   SCIP_Bool    initial,            /**< should the LP relaxation of 
                                         constraint be in the initial LP? */
   SCIP_Bool    separate,           /**< should the constraint be 
                                         separated during LP processing? */
   SCIP_Bool    enforce,            /**< should the constraint be enforced 
                                         during node processing? */
   SCIP_Bool    check,              /**< should the constraint be checked 
                                         for feasibility? */
   SCIP_Bool    propagate,          /**< should the constraint be propagated 
                                         during node processing? */
   SCIP_Bool    local,              /**< is constraint only valid locally? */
   SCIP_Bool    modifiable,         /**< is constraint modifiable (subject 
                                         to column generation)? */
   SCIP_Bool    dynamic,            /**< is constraint dynamic? */
   SCIP_Bool    removable           /**< should the constraint be removed 
                                         from the LP due to aging or
                                         cleanup? */
   );

/** Creates and captures a constraint which will be used as a separator. This
  * method recieves in input the necessary parameters to distinguish between a
  * lazy constraint separator and a user cut one. In particular, the relevant
  * parameters are:
  *   - separate: set to TRUE for uc;
  *   - enforce: set to TRUE for lc;
  *   - check: set to TRUE for lc.
 */
 SCIP_RETCODE SCIPcreateSCIPMILPSolver_basiccb(
   SCIP*        scip,               /**< SCIP data structure */
   SCIP_CONS**  cons,               /**< pointer to hold the created
                                         constraint */
   const char*  name,               /**< name of constraint */
   const char*  Conhdlr_name,       /**< name of constraint handler */
   std::vector< SCIP_VAR * > vars,  /**< SCIP vars */
   SCIP_Bool    separate,           /**< should the constraint be 
                                        separated during LP processing? */
   SCIP_Bool    enforce,            /**< should the constraint be enforced 
                                         during node processing? */
   SCIP_Bool    check               /**< should the constraint be checked 
                                         for feasibility? */
   );

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class SCIPMILPSolver )

/*--------------------------------------------------------------------------*/
/*--------------------- Class SCIPMILPSolver_CBK ---------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __SCIPMILPSOLVER_CBK_H
 #define __SCIPMILPSOLVER_CBK_H
 
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/*
 * SCIPMILPSolver_CBK is a tool developed for SCIPMILPSolver, in order 
 * to generate valid inequalities or even facets of the polyhedron described 
 * by a single constraint or a subset of the constraints of a single 
 * constraint class. It is used for enforcing lazy constraints or user cuts.
 * 
 * For detailed instruction on how to specify which type of cuts should be 
 * considered, refer to the description of the parameter IntCutSepPar.

* The SCIPMILPSolver_CBK class derives from scip::ObjConshdlr and it
  * creates lazy constraint/user cuts to be added within a SMS++ model 
  * handled by SCIPMILPSolver.  */

class SCIPMILPSolver_CBK : public scip::ObjConshdlr
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

 SCIPMILPSolver_CBK( SCIP* scip, /**< SCIP data structure */
    SMSpp_di_unipi_it::SCIPMILPSolver* scipmilpsolver, /**< "parent" 
                                    * SCIPMILPSolver from which the Constraint 
                                    * handler has been called. */
    unsigned char CutSepPar      /* Bitwise encoded parameter to understand
                                  * at which depth separation is enabled. */
    );

 ~SCIPMILPSolver_CBK(){};

/** @} ---------------------------------------------------------------------*/
/*--------------------- FUNDAMENTAL CALLBACK METHODS -----------------------*/
/*--------------------------------------------------------------------------*/

/** constraint enforcing method of constraint handler for LP solutions
*
*  The method is called at the end of the node processing loop for a node 
*  where the LP was solved. The LP solution has to be checked for 
*  feasibility.
*
*  In this function we add new lazy constraints (lc) in the model.
*  NOTE: we are sure that a new lc can be added, because first a SCIP_CHECK
*  method has declared that separation is possible. 
*
*  Possible return values for *result:
*  - SCIP_CUTOFF     : the node is infeasible in the variable's bounds and 
*                      can be cut off
*  - SCIP_SEPARATED  : a cutting plane was generated
*  - SCIP_INFEASIBLE : at least one constraint is infeasible, but it was not 
*                      resolved
*  - SCIP_FEASIBLE   : all constraints of the handler are feasible
*/
 virtual SCIP_DECL_CONSENFOLP(scip_enfolp) override;

/** separation method of constraint handler for LP solution
*
*  Separates all constraints of the constraint handler. The method is called in
*  the LP solution loop, which means that a valid LP candidate exists.
*
*  Possible return values for *result (if more than one applies, the first in 
*  the list should be used):
*  - SCIP_CUTOFF     : the node is infeasible in the variable's bounds and 
*                      can be cut off
*  - SCIP_SEPARATED  : a cutting plane was generated
*  - SCIP_INFEASIBLE : at least one constraint is infeasible, but it was not 
*                      resolved
*  - SCIP_FEASIBLE   : all constraints of the handler are feasible
*/
 virtual SCIP_DECL_CONSSEPALP(scip_sepalp) override;

/** constraint enforcing method of constraint handler for pseudo solutions
*
*  The method is called at the end of the node processing loop for a node 
*  where the LP was not solved. The pseudo solution has to be checked for 
*  feasibility. If possible, an infeasibility should be resolved by
*  branching, reducing a variable's domain to exclude the solution or adding 
*  an additional constraint. Separation is not possible, since the LP is 
*  not processed at the current node. All LP informations like
*  LP solution, slack values, or reduced costs are invalid and must not 
*  be accessed.
*
*  NOTE: At the moment in the solving loop of the algorithm SMS++ can't
*  separate pseudo-solution. For this reason this function is not yet
*  implemented
*
* Possible return values for *result:
*  - SCIP_DIDNOTRUN  : the enforcement was skipped 
*/
 virtual SCIP_DECL_CONSENFOPS(scip_enfops) override;

/** feasibility check method of constraint handler for primal solutions
*
*  The given solution has to be checked for feasibility.
*
*  In this method we check if possibly new lazy constraint
*  can be added to the model.
* 
*  Possible return values for *result:
*  - SCIP_INFEASIBLE : at least one constraint of the handler is infeasible
*                      (i.e., a new cut can be added)
*  - SCIP_FEASIBLE   : all constraints of the handler are feasible
*/
   virtual SCIP_DECL_CONSCHECK(scip_check) override;

/** variable rounding lock method of constraint handler
*
*  This method is called, after a constraint is added or removed from 
*  the transformed problem. It should update the rounding locks of all 
*  associated variables with calls to SCIPaddVarLocksType(),
*  depending on the way, the variable is involved in the constraint:
*  - If the constraint may get violated by decreasing the value of a 
*    variable, it should call SCIPaddVarLocksType(scip, var, 
*    SCIP_LOCKTYPE_MODEL, nlockspos, nlocksneg), saying that rounding 
*    down is potentially rendering the (positive) constraint infeasible 
*    and rounding up is potentially rendering the negation of the constraint 
*    infeasible.
*  - If the constraint may get violated by increasing the value of a variable, 
*    it should call SCIPaddVarLocksType(scip, var, SCIP_LOCKTYPE_MODEL, 
*    nlocksneg, nlockspos), saying that rounding up is potentially rendering 
*    the constraint's negation infeasible and rounding up is potentially 
*    rendering the constraint itself infeasible.
*  - If the constraint may get violated by changing the variable in any
*    direction, it should call SCIPaddVarLocksType(scip, var,
*    SCIP_LOCKTYPE_MODEL, nlockspos + nlocksneg, nlockspos + nlocksneg).
*
*    NOTE: when creating the caallback method, we don't know which variables 
*    may get involved in future cuts or lazy constraints and in which
*    direction. Thus, the last method will be always called on all the
*    problem variables, in order to avoid SCIP from fixing them. 
*/
 virtual SCIP_DECL_CONSLOCK(scip_lock) override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- ADDITIONAL CALLBACK METHODS ------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Additional Callback Methods
 *  @{ */

/** transforms constraint data into data belonging to the transformed
 *  problem */
   virtual SCIP_DECL_CONSTRANS(scip_trans) override;

/** frees specific constraint data */
   virtual SCIP_DECL_CONSDELETE(scip_delete) override;

 protected:

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /* parent *milpsolver from which the separator* is called */
 SMSpp_di_unipi_it::SCIPMILPSolver* parent_scipmilpsolver;

 /* Bitwise encoded parameter to understand at which dept separation is 
  * enabled: 
  *   bit 0 : 1 (+1) if separation is performed at the root node only
  *
  *   bit 1 : 1 (+2) if separation is performed at every other node except 
  *                  the root one*/
 unsigned char DepthPar;

/*--------------------------------------------------------------------------*/

 };  // end( class SCIPMILPSolver_CBK )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* __SCIPMILPSOLVER_CBK_H.h included */

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* SCIPMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*----------------------- End File SCIPMILPSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
