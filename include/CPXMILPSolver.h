/*--------------------------------------------------------------------------*/
/*--------------------------- File CPXMILPSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the CPXMILPSolver class.
 *
 * CPXMILPSolver implements a general purpose solver that is able to tackle a
 * MI-QCQP problem (the objective can be nonconvex but all quadratic
 * constraints must be convex) expressed by a Block using IBM CLPEX.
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

#ifndef __CPXMILPSOLVER_H
 #define __CPXMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>
#include <exception>
#include <functional>
#include <map>
#include <mutex>
#include <unordered_set>

#include "MILPRelaxationSolver.h"

// the parameters of CPLEX, those of the version of its header, or with
// MILPSolver_CPLEX_RUNTIME, where the library of CPLEX is opened when it is
// used [see CPXMILPSolverAPI.h], those of the most recent version of
// CPLEX whose header has been at hand, 22.1.1
#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#if MILPSolver_CPLEX_RUNTIME
 typedef struct cpxenv * CPXENVptr;
 typedef struct cpxlp * CPXLPptr;
 typedef struct cpxcallbackcontext * CPXCALLBACKCONTEXTptr;
 typedef long long CPXLONG;
 #define CPXMILPSolver_PARS CPX22010100
#else
 #include <ilcplex/cplex.h>
 #define CPXMILPSolver_PARS BOOST_PP_CAT( CPX , CPX_VERSION )
#endif
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( CPXMILPSolver_PARS , _defs.h ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it {

 class LinearFunction;  // forward declaration of LinearFunction

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS CPXMILPSolver ------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving MILP problems via CPLEX
/** The CPXMILPSolver class derives from MILPSolver and extends the
 * base class to solve MILP problems using CPLEX.
 *
 * The CPXMILPSolver can be registered to any kind of Block (assuming that
 * it contains a MILP formulation) and it uses the base class functionalities
 * to build a matricial representation of a MILP problem, then it solves it
 * using CPLEX through its Callable Library. Moreover, it implements the
 * interface that MILPSolver provides for processing modifications.
 *
 * The main logic is in compute(). This method copies the vectors that describe
 * the LP problem into a CPLEX environment, it processes the modifications and
 * then solves the problem.
 * get_var_solution() retrieves the values of the variables from CPLEX, saves
 * them into the Block variables and evaluates the objective function.
 *
 * Besides the parameters of MILPSolver, the user can include in the
 * configuration all the parameters supported by CPXsetintparam() (and
 * CPXsetlongparam()), CPXsetdblparam() and CPXsetstrparam(), under the
 * names that CPXgetparamnum() knows, e.g., CPXPARAM_Threads or
 * CPXPARAM_Preprocessing_Presolve (see the CPLEX Callable Library
 * reference manual for all of them). The parameters of Solver that CPLEX
 * has a counterpart of are mapped onto it:
 *
 * - intMaxIter    = CPXPARAM_MIP_Limits_Nodes, the nodes of the
 *                   branch-and-bound, hence of no effect on an LP
 * - intMaxSol     = CPXPARAM_MIP_Pool_Capacity
 * - intMaxThread  = CPXPARAM_Threads
 * - intLogVerb    = CPXPARAM_ScreenOutput
 * - dblMaxTime    = CPXPARAM_TimeLimit
 * - dblRelAcc     = CPXPARAM_MIP_Tolerances_MIPGap
 * - dblAbsAcc     = CPXPARAM_MIP_Tolerances_AbsMIPGap
 * - dblRAccSol    = CPXPARAM_MIP_Pool_RelGap
 * - dblAAccSol    = CPXPARAM_MIP_Pool_AbsGap
 * - dblFAccSol    = CPXPARAM_Simplex_Tolerances_Feasibility
 * - dblIntFeasTol = CPXPARAM_MIP_Tolerances_Integrality
 *
 * while dblUpCutOff and dblLwCutOff stop a MIP solve from the callback as
 * soon as the bound or the incumbent of the search reaches them, and on an
 * LP the one the dual simplex certifies is given to CPLEX as the limit on
 * its objective [see set_lp_cutoff()]. The solutions of the pool of CPLEX
 * are not read back: only the best one is written in the Block.
 *
 * A parameter of the back-end and the parameter of Solver mapped onto it
 * are the same parameter: whichever of the two names is set last in the
 * ComputeConfig (its parameters are set in the order they are written, the
 * int ones before the double ones) gives the value. A name that is neither
 * one of SMS++ nor one of the back-end makes set_ComputeConfig() throw
 * std::invalid_argument, unless the ComputeConfig is "relaxed". All the
 * defaults of the mapped parameters are those of the back-end, not those
 * of Solver. */

class CPXMILPSolver : public MILPRelaxationSolver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name public types of CPXMILPSolver
 * @{ */

 /// enum for integer parameters
 enum int_par_type_CPXS {
  // note: intCutSepPar has moved to MILPSolver base (enum int_par_type_MILP)
  intFirstCPLEXPar = intLastAlgParMRS ,   ///< first CPLEX int/long parameter
  /// first allowed new int parameter for derived classes
  intLastAlgParCPXS = intFirstCPLEXPar + CPX_NUM_INT_PARS
  };

 /// enum for double parameters
 enum dbl_par_type_CPXS {
  /// first CPLEX double parameter
  dblFirstCPLEXPar = dblLastAlgParMRS,
  /// first allowed new double parameter for derived classes
  dblLastAlgParCPXS = dblFirstCPLEXPar + CPX_NUM_DBL_PARS
  };

 /// enum for string parameters
 enum str_par_type_CPXS {
  /// first CPLEX string parameter
  strFirstCPLEXPar = strLastAlgParMRS,
  /// first allowed new string parameter for derived classes
  strLastAlgParCPXS = strFirstCPLEXPar + CPX_NUM_STR_PARS
  };

 /// enum for vector-of-int parameters
 enum vint_par_type_CPXS {
  /// indices of separation Configurations in the "Configuration DB"
  vintCutSepCfgInd = vintLastAlgParMILP ,
  /// first allowed new vector-of-iint parameter for derived classes
  vintLastAlgParCPXS
  };

 /// enum for vector-of-string parameters
 enum cstr_par_type_CPXS {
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

/** @} ---------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 * @{ */

 CPXMILPSolver( void );

 ~CPXMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Methods derived from base classes
 * @{ */

 // note: the public compute() entry point is inherited from MILPSolver;
 // CPXMILPSolver implements only the CPLEX-specific solve in
 // guts_of_compute() below (protected)

 /// returns a valid lower bound on the optimal objective function value
 OFValue get_lb( void ) override;

 /// returns a valid upper bound on the optimal objective function value
 OFValue get_ub( void ) override;

 /// returns the value of the current solution, if any
 OFValue get_var_value( void ) override;

 /// moves to the next solution of the pool of CPLEX, if any
 /** After a MIP solve, the first get_var_solution() writes the incumbent;
  * each call to new_var_solution() that returns true moves to another
  * solution of the pool of CPLEX, whose size is intMaxSol
  * (CPXPARAM_MIP_Pool_Capacity), the better ones first, the incumbent
  * being left out. get_var_solution() then writes it, and get_ub() (or
  * get_lb() if the problem is to be maximized) gives its value, as
  * Solver::new_var_solution() prescribes. The value is the one of the x
  * of the solution, computed on the objective of the problem, and not the
  * one that CPLEX gives with it, which in the pool of a MIQP may be that
  * of another point; a solution whose x is that of one before it, as of
  * the incumbent, is left out, since the pool of CPLEX may have the same
  * x twice. The order is that of the solve: the next compute() starts
  * again from the incumbent. There is no pool after a continuous solve,
  * nor after free_workspace(). */
 [[nodiscard]] bool new_var_solution( void ) override;

 /// tells whether a solution is available
 bool has_var_solution( void ) override;

 /// tells whether the current solution is feasible
 bool is_var_feasible( void ) override;

 /// writes the current solution in the Block
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the primal solution of the last compute(), by column [see
 /// MILPSolver::get_col_solution()]
 void get_col_solution( std::vector< double > & x ) override;

 /// the basis of the last solve
 /** A MILPSolverState with the statuses of the columns and of the rows of
  * the problem of CPLEX, those kept by free_workspace() or given by
  * put_State() if the next solve has not been done yet; nullptr if there
  * is none, i.e., the last solve has not left a basic solution (say, a
  * MIP, or a barrier without crossover). */

 [[nodiscard]] State * get_State( void ) const override;

 /// the basis the next solve of a continuous problem starts from
 /** A MILPSolverState of a CPXMILPSolver, which the next solve gives CPLEX
  * [see restore_basis()], and which is dropped if the problem has another
  * number of columns or rows by then; any other State is ignored. A basis
  * is only used by the simplex method: on a QP, the method of qpmethod has
  * to be a simplex one for it to matter. */

 void put_State( const State & state ) override;

 /// as put_State( const State & ), moving the statuses
 void put_State( State && state ) override;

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
 bool has_dual_solution( void ) override;

 /// tells whether the current dual solution is feasible
 bool is_dual_feasible( void ) override;

 /// writes the current dual solution in the Block
 void get_dual_solution( Configuration * solc = nullptr ) override;

 /// tells whether a dual unbounded direction is available
 bool has_dual_direction( void ) override;

 /// writes the current dual unbounded direction in the Block
 void get_dual_direction( Configuration * dirc = nullptr ) override;

 /// writes the LP on the specified file
 void write_lp( const std::string & filename ) override;

 /// returns the number of nodes used to solve a MIP
 [[nodiscard]] int get_nodes( void ) const override;

 /// clears the CPLEX environment
 void clear_problem( unsigned int what ) override;

 /// loads the problem into CPLEX
 void load_problem( void ) override;

 /// returns the number of nodes used to solve a MIP
 [[nodiscard]] int get_explored_nodes( void ) const override;

 /// returns the estimated number of nodes left
 [[nodiscard]] long get_left_nodes( void ) const override;

 /// Returns a true value if a feasible solution is known, 
 //  false otherwise.
 [[nodiscard]] bool has_feasible_sol( void ) override;

 /// Returns elapsed solver runtime (in second).
 [[nodiscard]] double get_runtime( void ) const override;

 /// Returns a unique identifier for the node currently being explored  
 //  in the branch-and-bound algorithm for a MIP problem.  
 //  
 /// NOTE: This method should only be called during the callback process  
 //  and in specific situations (e.g., when a new incumbent solution is found,
 //  and you need to identify the node from which it originates).  
 [[nodiscard]] long get_id_node( void ) const override;

/** 
 * Adds multiple MIP starts to a MIP problem. This function allows the solver 
 * to receive multiple sets of starting values by providing vectors of variable
 * indices and corresponding values for each start.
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
 /** Set the "int" parameters specific of CPXMILPSolver, together with the
  * parameters of MILPSolver that CPXMILPSolver actually "listens to" and all
  * parameters supported by Cplex:
  *
  * - intMaxThread: maps to CPXPARAM_Threads. The current and default values
  *   are read from CPLEX. A solve whose threads CPLEX cannot create is run
  *   again on one thread [see solve_or_one_thread()].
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
  *   bit 3-4: encode how user cuts are added to Cplex
  *            0 (+0) as CPX_USECUT_FILTER, i.e., "The cut is treated exactly
  *                   as cuts generated by CPLEX; that is, CPLEX applies its
  *                   filtering process and can possibly not even add the cut
  *                   to the relaxation, for example, if CPLEX deems other
  *                   cuts more effective, or if the cut is too dense."
  *            1 (+8) as CPX_USECUT_PURGE, i.e., "The cut is added to the
  *                   relaxation but can be purged later on if CPLEX deems
  *                   the cut ineffective."
  *            2 (+16) as CPX_USECUT_FORCE, i.e., "The cut is added to the
  *                    relaxation and stays there"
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
 /** Set the vector-of-int parameters specific of CPXMILPSolver (note that
  * Cplex itself does not have any):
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
 /** Set the vector-of-string parameters specific of CPXMILPSolver (note that
  * Cplex itself does not have any):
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
  * par as a CPLEX parameter. */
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
  * par as a CPLEX parameter. */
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
  * par as a CPLEX parameter. */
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
  * par as a CPLEX parameter. */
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
  * par as a CPLEX parameter. */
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
 /** The implementation of CPLEX "generic" callback, which is used to check
  * for having reached prescribed upper/lower bounds and for user cuts / lazy
  * constraint separation, just calls this method.
  *
  * IMPORTANT NOTE: CPLEX has a different stance than SMS++ on dynamic
  *                 Constraint, in the sense that those that are added inside
  * a callback are not permanently added to the formulation and may be
  * discarded whole. In contrast, for SMS++ dynamic Constraint are
  * first-class citizens of the formulation. To reconcile this two different
  * viewpoints,
  *
  *     THE Modification ADDING DYNAMIC Constraint ARE *NOT* REMOVED FROM
  *     THE QUEUE OF ACTIVE Modification
  *
  * As a result, when Cplex terminates and gets re-solved (if ever), the
  * dynamic Constraint will be properly added to the formulation. This is
  * consistent with the view that Modification happening when the Solver is
  * running must not *necessarily* be immediately acted upon by changing the
  * model that the Solver is solving.
  *
  * The method throws nothing, since it is called by CPLEX, possibly in one
  * of its threads: an exception of the separation (or of CPLEX) is kept,
  * the method returns nonzero, so that CPLEX stops, and the exception is
  * thrown again by compute() once CPXmipopt() has returned. */

 int callback( CPXCALLBACKCONTEXTptr context , CPXLONG contextid ) noexcept;
 
/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// one column per quadratic row, for its auxiliary variable, after those
 /// of MILPRelaxationSolver
 /** The column v of q x + v <= q_0 , v >= x^T Q x [see cpx_quad_var_aux];
  * that of a quadratic row with no linear part stays inert, and free for a
  * quadratic row added later [see cpx_free_aux]. */
 std::pair< int , int > reserved_slots( void ) override {
  const auto [ c , r ] = MILPRelaxationSolver::reserved_slots();
  cpx_aux_col0 = c;
  cpx_aux_cols = numquadrows;
  return( std::make_pair( c + cpx_aux_cols , r ) );
  }

 /// the quadratic rows are taken, and added and removed in place
 /** A new quadratic row with a linear part takes for its \f$ v \f$ a
  * reserved column that is free [see cpx_free_aux], or else a fake dynamic
  * one [see MILPSolver::add_fake_cols()], which goes with the row. */
 bool takes_quad_rows( void ) const override { return( true ); }

 /// CPLEX back-end solve, called by MILPSolver::compute()
 /** Performs the actual CPLEX optimisation. Locking, Modification
  * processing and the LP cut-separation loop (intRelaxIntVars == 2) are
  * all handled by MILPSolver::compute(). */

 int guts_of_compute( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// answers compute() from the optimal basis of the last solve, if it can
 /** The last solve of an LP that has ended optimal has left its solution,
  * its basis and the bounds it was solved with [see keep_basis()], which
  * MILPSolver::move_basis() moves to the bounds of the problem now, with
  * one CPXftran() on the factorization CPLEX has and the tolerances
  * CPXPARAM_Simplex_Tolerances_Feasibility and _Optimality [see
  * intCertifyBasis]. CPLEX itself is not called: the solution, optimal or
  * that of a dual simplex stopped by the cutoff, is answered by what is
  * kept until the next solve, as after free_workspace(). It answers
  * nothing (kUnEval) with intFreeWorkspace, whose copy of the problem has
  * no factorization, and if CPLEX has none at hand after the bounds have
  * changed. */

 int certify_bounds( void ) override;

/*--------------------------------------------------------------------------*/
 /// gives the back-end the limit out of the estimate of the optimal value
 /** The limit [see MILPSolver::set_objective_limit()] becomes the cutoff of
  * the search of CPLEX, the upper one (UpperCutoff) of a minimization and
  * the lower one (LowerCutoff) of a maximization, without the constant of
  * the objective, which CPLEX lacks. Returns false if a limit is set already
  * that is not weaker. */

 bool set_objective_limit( double limit ) override;

 /// gives back the limit that set_objective_limit() has changed
 void reset_objective_limit( void ) override;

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
/** @name Methods for modifying the constructed CPLEX problem
 *
 *  These methods implement the "Modification interface" of MILPSolver, so
 *  that all Modification are applied to the CPLEX formulation.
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

 /// the costs are written in the solver by CPXchgobj() [see
 /// set_linear_objective()]
 bool can_write_obj_coefs( void ) override { return( true ); }

 /// the reserved rows and columns are written by CPXchgcoeflist(),
 /// CPXchgrhs() and CPXchgbds() [see MILPSolver::reserved_slots()]
 bool can_write_reserved_slots( void ) override { return( true ); }

 void set_reserved_coefs( const std::vector< int > & rows ,
			  const std::vector< int > & cols ,
			  const std::vector< double > & vals ) override;

 void set_reserved_rhs( const std::vector< int > & rows ,
			const std::vector< double > & rhs ) override;

 void set_reserved_col_bounds( const std::vector< int > & cols ,
			       const std::vector< double > & lb ,
			       const std::vector< double > & ub ) override;

 /// adds the whole column of each of the given Variable in one operation
 /** The columns are added by one CPXnewcols() with their costs [see
   * add_dynamic_variables()], and get their entries in one
   * CPXchgcoeflist() [see MILPSolver::add_columns()]. */

 bool add_columns( const std::vector< Variable * > & vars ,
           const std::vector< const GroupModification * > & gmods ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// removes the whole column of each of the given Variable
 /** One CPXdelsetcols() for all of them, and none of the coefficients is
   * touched: the deletion takes them away [see MILPSolver::remove_columns()].
   */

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
 /** The entries of the rows go out with one CPXchgcoeflist() and the costs
  * with one CPXchgobj(), with the old costs read together [see
  * get_obj_coefficients()] and the deltas of a column the group touches more
  * than once summed [see MILPSolver::change_coefficients()]. */

 bool change_coefficients(
               const std::vector< const FunctionMod * > & mods ) override;

 /// One CPXchgbds() for the whole set of fixings
 /** Fixing a column is writing its two bounds, each column being named
   * once with the last state the batch gives it; a batch carrying a
   * change of integrality is refused [see
   * MILPSolver::change_variables()]. */

 bool change_variables(
             const std::vector< const VariableMod * > & mods ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the bounds of a whole group of columns in one operation
 /** One CPXchgbds() for all of them [see MILPSolver::change_bounds()]. */

 bool change_bounds(
        const std::vector< const OneVarConstraintMod * > & mods ) override;

 /// writes the sides of a whole group of rows in one operation
 /** One CPXchgrhs(), one CPXchgsense() and, for the ranged rows, one
  * CPXchgrngval(); relaxing and enforcing a Constraint are left to the
  * one-by-one path [see MILPSolver::change_sides()]. */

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
 /// Objective, leaving the coefficients of the other ones [see
 /// MILPSolver::removal_deltas()]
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
 /** All the rows go in one CPXaddrows(), in the order of \p cons, and the
  * ranges of the ranged ones in one CPXchgrngval() after it; a row with
  * \f$ lhs > rhs \f$ is added as an equality at its rhs [see
  * MILPSolver::track_inverted_row()]. */

 void add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons ) override;

 /// adds a single new dynamic bound (OneVarConstraint)
 void add_dynamic_bound( const OneVarConstraint * con ) override;

 /// adds a single new dynamic ColVariable
 void add_dynamic_variable( const ColVariable * var ) override;

 /// adds several dynamic ColVariable with one CPXnewcols()
 void add_dynamic_variables(
             const std::vector< const ColVariable * > & vars ) override;

 /// adds the dynamic ColVariable with the given costs
 /** As add_dynamic_variables(), the columns being born with the costs in
  * \p obj, of the same size as \p vars, rather than zero. */
 void add_dynamic_variables( const std::vector< const ColVariable * > & vars ,
                             const std::vector< double > & obj );

 /// removes a single dynamic FRowConstraint
 void remove_dynamic_constraint( const FRowConstraint * con ) override;

 /// removes several dynamic FRowConstraint with one CPXdelsetrows()
 void remove_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons ) override;

 /// removes a single dynamic ColVariable
 void remove_dynamic_variable( const ColVariable * var ) override;

 /// removes several dynamic ColVariable with one CPXdelsetcols()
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

/** @} ---------------------------------------------------------------------*/
 /// maps a Solver integer parameter into a Cplex one
 /** Maps the Solver integer parameter \p par into a Cplex one;
  * returns a positive number of it is an int parameter and a negative
  * number if it is a long one. Returns 0 if not a Cplex parameter. */
 int cpx_int_par_map( idx_type par ) const;
 
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// maps a Solver double parameter into a Cplex one (or 0)
 int cpx_dbl_par_map( idx_type par ) const;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 CPXENVptr env; ///< CPLEX environment
 CPXLPptr lp;   ///< CPLEX LP problem

 bool f_callback_set;  // true if the callback has been set
 int f_lp_cutoff_par = 0;      ///< the limit set_lp_cutoff() has set
 double f_saved_cutoff = 0;    ///< its value before set_lp_cutoff()
 int f_saved_method = 0;       ///< LPMethod before set_lp_cutoff()
 int f_est_limit_par = 0;      ///< the cutoff set_objective_limit() has set
 double f_saved_est_limit = 0; ///< its value before set_objective_limit()

 /// the solution of the last solve, kept by free_workspace()
 /**< Valid from the end of the solve that free_workspace() follows to the
  * start of the next one: the copy of the problem that replaces the solved
  * one has no solution, and the problem only changes within compute(),
  * before the solve [see MILPSolver::process_modifications()]. */
 struct KeptSolution {
  bool valid = false;
  int stat = 0;                  ///< CPXgetstat()
  int method = 0;                ///< the four outputs of CPXsolninfo()
  int type = 0;
  int pfeas = 0;
  int dfeas = 0;
  double objval = 0;             ///< CPXgetobjval()
  int bestobj_err = 0;           ///< the error of CPXgetbestobjval(), if any
  double bestobjval = 0;         ///< CPXgetbestobjval()
  std::vector< double > x;       ///< CPXgetx()
  std::vector< double > pi;      ///< CPXgetpi()
  std::vector< double > dj;      ///< CPXgetdj()
  };
 KeptSolution f_kept;

 /// for each basic variable of f_cert, -1 if it is the slack of a row whose
 /// column is \f$ - e_i \f$, 1 otherwise [see logical_sign()]
 std::vector< double > f_cert_tau;

 /// the sign of the column of the slack of a row, by its sense
 std::map< char , double > f_logical_sign;

 int f_cert_method = 0;  ///< the method of the solve f_cert comes from

 /// the solution of the pool that get_var_solution() writes, -1 for the
 /// incumbent [see new_var_solution()]
 int f_pool_sol = -1;

 /// the solutions of the pool in the order they are given, their values,
 /// those of their x, and the next one, -1 if the order is still to be
 /// made
 std::vector< int > f_pool_order;
 std::vector< double > f_pool_vals;
 int f_pool_next = -1;

 /// the basis kept by free_workspace() or given by put_State(), until the
 /// next solve
 /**< The rows and the columns added or deleted in between are added to or
  * deleted from it too [see basis_add() and basis_del()]. */
 std::vector< int > f_cstat;
 std::vector< int > f_rstat;

 /// the Farkas certificate of the last solve [see dual_farkas()]
 std::vector< double > f_farkas_y;
 double f_farkas_proof = 0;  ///< the second output of CPXdualfarkas()
 int f_farkas_status = -1;   ///< what CPXdualfarkas() gave, -1 if not read

 // note: CutSepPar (the bitwise-encoded cut/lazy separation parameter)
 // is now an inherited member of MILPSolver base

 /** vector containing the indices of the Configuration for the various
  * user cuts / lazy constraints separations in the "Configuration DB" */
 std::vector< int > CutSepCfgInd;

 /** vector containing the filenames used to load of the Configuration of
  * the "Configuration DB" */
 std::vector< std::string > ConfigDBFName;

 /// the "Configuration DB" istself
 std::vector< Configuration * > v_ConfigDB;

 /// the callback that runs in this thread
 /** CPLEX may run the callback in several threads at once, so the context
  * of the call is kept per thread, together with the CPXMILPSolver whose
  * callback it is: the methods that ask CPLEX about the current node (say,
  * get_lb() from a separation) use it only if it is theirs. The record of
  * an enclosing call (the callback of another CPXMILPSolver, solving inside
  * a separation) is restored when the call ends [see callback()]. */
 struct CallbackFrame {
  const CPXMILPSolver * who = nullptr;   ///< whose callback it is
  CPXCALLBACKCONTEXTptr context = nullptr;  ///< its context
  CPXLONG id = 0;                        ///< its context id
  };

 static thread_local CallbackFrame f_cb_frame;
 ///< the callback that runs in this thread, if any

 /// the context of the callback of this CPXMILPSolver in this thread
 CPXCALLBACKCONTEXTptr current_context( void ) const {
  return( f_cb_frame.who == this ? f_cb_frame.context : nullptr );
  }

 /// the context id of the callback of this CPXMILPSolver in this thread
 CPXLONG current_context_id( void ) const {
  return( f_cb_frame.who == this ? f_cb_frame.id : 0 );
  }

 /** double storing the timestamp when optimization begins. */
 double starting_time;

 /// the mutex to ensure that CPLEX threads do not overstep in the callback
 /** Since CPLEX is multi-threaded, lock()-ing the Block with the f_id of
  * CPXMILPSolver is not enough to prevent concurrent access to it. This is
  * an issue in che callback(), in particular when user cuts / lazy
  * constraints separation is required, and therefore 1) a solution has to
  * be written in the Variable, 2) generate_dynamic_constraints() has to be
  * called, which may cause the addition of new dynamic Constraint to the
  * Block. Thus, CPXMILPSolver will use this mutex to ensure mutual exclusion
  * of the CPLEX threads for the critical sections of the callback(). */
 std::mutex f_callback_mutex;

 std::atomic< bool > f_cb_failed{ false };
 ///< true if callback() has caught an exception, kept in f_cb_exception

 std::exception_ptr f_cb_exception;
 ///< the first exception caught by callback(), thrown again by compute()

 int guts_of_callback( CPXCALLBACKCONTEXTptr context , CPXLONG contextid );
 ///< the body of callback(), which may throw

 /* In CPXMILPSolver we handle quadratic constraints like 
  * q x + x^T Q x <= q_0 by considering different scenarios:
  *
  *  - if q is null, then we simply add the constraint x^T Q x <= q_0
  *
  *  - otherwise, we build two separate constraint: q x + v <= q_0 
  *    and v >= x^T Q x, with v being an auxiliary variable. This is 
  *    because CPLEX does not allow to directly modify quadratic 
  *    constraints. v is a column reserved at load_problem() [see
  *    reserved_slots()]: the one of the k-th quadratic row is
  *    first_reserved_col() + cpx_aux_col0 + k, so that the indices of the
  *    base are those of CPLEX; that of a quadratic row added later is a
  *    reserved one left free [see cpx_free_aux] or a fake dynamic one.
  *    cpx_quad_var_aux and cpx_quad_con_aux, with length equal to the
  *    number of rows (or empty if no row has been quadratic) and value -1
  *    for a linear row, give the column v and the index of the quadratic
  *    constraint of each row.
  *
  * NOTE: The set of indices of quadratic and linear rows are disjoint. 
  * For this reason, if the n-th constraint is quadratic, we will store 
  * in cpx_quad_con_aux[n] the index of the quadratic constraint in the
  * relative set. */
  std::vector< int > cpx_quad_var_aux;
  std::vector< int > cpx_quad_con_aux;

 /// the sorted indices of the quadratic rows with no linear part
 /**< CPLEX has no linear row for them [see load_problem()]. */
 std::vector< int > cpx_qrows_nolin;

 /// the reserved columns that are the \f$ v \f$ of no row
 /**< Those of the quadratic rows with no linear part, or with no quadratic
  * part, at the load, and those of the dynamic quadratic rows of the load
  * since removed; they are inert, and the next quadratic row with a linear
  * part added takes the last one. */
 std::vector< int > cpx_free_aux;

 int cpx_aux_col0 = 0;  ///< the first reserved column of the v, from
                        ///< first_reserved_col() [see reserved_slots()]
 int cpx_aux_cols = 0;  ///< the reserved columns of the v

 /// the index in CPLEX of the linear row of row \p i of the problem
 /** CPLEX has a linear row for each row but the quadratic ones with no
  * linear part [see cpx_qrows_nolin]; \p i must not be one of these. */
 [[nodiscard]] int cpx_linear_row( int i ) const {
  return( i - int( std::lower_bound( cpx_qrows_nolin.begin() ,
                                     cpx_qrows_nolin.end() , i ) -
                   cpx_qrows_nolin.begin() ) );
  }

 /// a column for the \f$ v \f$ of a new quadratic row, free in CPLEX
 /** The last of cpx_free_aux if there is one, else a new fake dynamic
  * column [see MILPSolver::add_fake_cols()], appended in CPLEX too. */
 int cpx_take_aux( void );

 /// CPXaddqconstr() for row \p row, with the linear part v if \p aux >= 0
 /** Refuses the problem [see MILPSolver::refuse()], throwing
  * std::invalid_argument, if CPLEX refuses the row, and for a row with no
  * linear part and two finite sides (\p sense 'R'), which CPLEX would take
  * as one of sense 'L'. */
 void cpx_add_qconstr( int row , int aux , char sense , double rhs ,
                       const std::vector< int > & qidx1 ,
                       const std::vector< int > & qidx2 ,
                       const std::vector< double > & qcoeff ,
                       const char * name );

 /// gives CPLEX the type of the problem as it is now
 /** The one of int_vars, of the quadratic constraints and of the quadratic
  * Objective that CPLEX has, i.e., the one a load gives; a FIXED one is
  * kept if it is that of the same problem. */
 void cpx_retype( void );

 /// the columns v once the sorted columns \p del are deleted
 /** Throws std::logic_error if one of them is in \p del. */
 void cpx_shift_aux( const std::vector< int > & del );

 /// true if row i is a quadratic constraint
 /** After load_problem() the base representation, q_part included, is gone
  * [see MILPSolver::clear_problem()], and what is left is this. */
 bool is_quad_row( int i ) const {
  return( ( i < int( cpx_quad_con_aux.size() ) ) &&
          ( cpx_quad_con_aux[ i ] != -1 ) );
  }

 // function to retrieve actual idx of constraint. In CPLEX indices of
 // linear and quadratic constraint are disjoint, so we need to retrieve
 // the actual index based on the type of constraint.
 int cpx_index_of_linear_constraint( const FRowConstraint * con ) const;
 
 /** @name Handling of CPLEX parameters
  *
  * The following maps are used to keep a relationship between SMS++ parameter
  * system and CPLEX parameters. This allows us to use CPLEX parameters
  * (See CPLEX Parameters Reference Manual from IBM) as they were SMS++
  * parameters with the same names, for example in configuration files.
  *
  * Note: since SMS++ does not support long parameters, both int and
  *       long CPLEX parameters are handled as SMS++ int parameters.
  * @{ */

 const static std::array< int , CPX_NUM_INT_PARS > SMSpp_to_CPLEX_int_pars;
 const static std::array< int , CPX_NUM_DBL_PARS > SMSpp_to_CPLEX_dbl_pars;
 const static std::array< int , CPX_NUM_STR_PARS > SMSpp_to_CPLEX_str_pars;

 const static std::array< std::pair< int , int > , CPX_NUM_INT_PARS >
  CPLEX_to_SMSpp_int_pars;
 const static std::array< std::pair< int , int > , CPX_NUM_DBL_PARS >
  CPLEX_to_SMSpp_dbl_pars;
 const static std::array< std::pair< int , int > , CPX_NUM_STR_PARS >
  CPLEX_to_SMSpp_str_pars;

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 double UpCutOff;  ///< externally set upper cutoff to terminate
 double LwCutOff;  ///< externally set lower cutoff to terminate
 
/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /** Returns the SMS++ status corresponding to the given
  * CPLEX status returned by CPXgetstat() in case of a LP/QP,
  * or by CPXgetsubstat() in case of a subproblem of a MIP. */
 static int decode_lqp_status( int status );

 /** Returns the SMS++ status corresponding to the given
  * CPLEX status returned by CPXgetstat() in case of a MIP. */
 static int decode_mip_status( int status );

 /** Returns the SMS++ status corresponding to the given
  * CPLEX error returned by CPXmipopt(), CPXlpopt() or CPXqpopt(). */
 static int decode_cpx_error( int error );

 /// gives a continuous model the cutoff of this Solver, if any
 /** The cutoff on the bound that the dual simplex certifies, i.e.,
  * dblUpCutOff of a minimization and dblLwCutOff of a maximization, becomes
  * the limit on the objective of the simplex of CPLEX (UpperObj or
  * LowerObj), and the method the dual simplex: when the dual objective
  * passes it the solve stops with the dual feasible basis it has, which is
  * the bound and gives, say, a valid Benders cut. A model with a quadratic
  * part is left alone. Returns whether it did, in which case
  * reset_lp_cutoff() gives back the limit and the method there were. */

 bool set_lp_cutoff( void );

 /// gives back the limit and the method set_lp_cutoff() has changed
 void reset_lp_cutoff( void );

 /// keeps the solution and the basis, and replaces the problem by a copy
 /** Called after each solve of an LP ending optimal or stopped by the
  * cutoff: the solution, the duals, the reduced costs and the basis are
  * kept, and the problem is replaced by a copy of itself, which has none of
  * the memory CPLEX keeps after a solve (several times that of the problem
  * itself) and the next solve, which starts from the kept basis, does not
  * need. If CPLEX cannot copy the problem, nothing changes. */

 void free_workspace( void );

 /// keeps the solution and the basis of an optimal LP [see f_cert]
 /** Called at the end of the solve of a continuous problem: f_cert is
  * filled if intCertifyBasis is positive, intFreeWorkspace is not, and the
  * problem is an LP (CPXPROB_LP) solved to optimality with a basic solution
  * and a factorization of its basis [see CPXgetbhead()]; it is emptied
  * otherwise. The rows are kept by their activity [see CPXgetax()], within
  * the sides that the sense, the right-hand side and the range give. */

 void keep_basis( void );

 /// the sign of the column of the slack of rows of the given sense
 /** The column that CPXftran() has for the slack of a row of sense \p sense
  * is \f$ \tau e_i \f$: \f$ \tau \f$ is found once per sense, as the
  * entry of \f$ B^{-1} e_i \f$ [see CPXbinvcol()] on the position \p k of
  * the slack of the basic row \p i, and kept [see f_logical_sign]. Returns
  * 0 if it is neither 1 nor -1. */

 double logical_sign( char sense , int i , int k );

 /// the sides \p rl and \p ru of the rows of the senses \p sns
 /** With the right-hand sides \p rhs and the ranges \p rng, as CPLEX has
  * them; a side that CPLEX has not is +- CPX_INFBOUND. Returns false if
  * some sense is not one of L, G, E and R. */

 static bool rows_sides( const std::vector< char > & sns ,
                         const std::vector< double > & rhs ,
                         const std::vector< double > & rng ,
                         std::vector< double > & rl ,
                         std::vector< double > & ru );

 /// gives the problem the basis kept by free_workspace() or given by
 /// put_State(), if any
 /** The basis has followed the rows and the columns added and deleted
  * since [see basis_add() and basis_del()]; one whose size is not that of
  * the problem is dropped, and the solve starts cold, and a number of basic
  * statuses other than that of the rows is made up with the slacks of the
  * last rows. */

 void restore_basis( void );

 /// the largest violation of a linear row by the solution, relative to
 /// the largest of 1 and the absolute right-hand side of the row
 /** Checks a QP that the simplex has solved from a basis: with ranged
  * rows, CPLEX may call optimal a point that violates one of them by its
  * range, and guts_of_compute() then solves the QP again from no basis. */

 [[nodiscard]] double max_row_violation( void ) const;

/*--------------------------------------------------------------------------*/
 /// optimizes a continuous problem, with the barrier after intIPMFallback
 /** Optimizes the LP, or the QP if is_qp, as CPXlpopt() or CPXqpopt()
  * do, but if intIPMFallback is positive and the method is not the barrier
  * already, the simplex is stopped after that many iterations (or at the
  * iteration limit, if smaller) and, if it is intIPMFallback that stopped
  * it, the problem is solved again by CPXbaropt(), with the crossover of
  * the default; the iteration limit is then restored. Returns the CPLEX
  * error code. */

 int optimize_ipm_fallback( bool is_qp );

 /// runs an optimizer of CPLEX, again on one thread if it cannot start its
 /// threads
 /** Calls \p solve, which runs an optimizer of CPLEX and returns its error
  * code. CPLEX gives CPXERR_THREAD_FAILED when it cannot create the
  * threads it asks for, i.e., when the process or its user is at the limit
  * of the threads or of the address space, as it happens on a machine
  * under heavy load; then, unless CPXPARAM_Threads is 1 already, \p solve
  * is called again with CPXPARAM_Threads = 1, which needs no thread but
  * the calling one, and the parameter is restored afterwards. Without the
  * second call the error would come back at every solve for as long as
  * the limit is reached, and compute() would return kError +
  * CPXERR_THREAD_FAILED each time. Returns the error code of the last
  * call. */

 int solve_or_one_thread( const std::function< int( void ) > & solve );

 /// runs an optimizer of CPLEX within what is left of dblMaxTime
 /** Calls \p solve, which runs an optimizer of CPLEX and returns its error
  * code, with CPXPARAM_TimeLimit (dblMaxTime, the limit of the whole
  * compute()) lowered to what is left of it [see MILPSolver::time_left()],
  * and gives the parameter back afterwards; returns what \p solve does. */

 int within_time( const std::function< int( void ) > & solve );

 /// appends to the kept basis, if any, k rows and the given columns
 /** A row is basic, a column is at its lower bound, or at its upper one if
  * it has none, or free and nonbasic if it has neither; \p lb and \p ub
  * are CPLEX bounds [see get_problem_bounds()]. */

 void basis_add( int k , const std::vector< double > & lb = {} ,
                 const std::vector< double > & ub = {} );

 /// deletes from the kept basis, if any, the given rows or columns
 /** \p del holds sorted and distinct indices, of rows if \p rows. */

 void basis_del( const std::vector< int > & del , bool rows );

 /// CPXdualfarkas() on the last solve, read once and kept
 /** Returns what CPXdualfarkas() returns, its outputs being in f_farkas_y
  * and f_farkas_proof. */

 int dual_farkas( void );

 /// the costs CPLEX has for the columns in idx
 /** Read with one CPXgetobj() over the range of \p idx if it is not much
  * larger than \p idx, else one per column. */

 std::vector< double > get_obj_coefficients(
                                       const std::vector< int > & idx ) const;

 /** @name The solution of the last solve
  * Each stands for the CPLEX call with the same arguments but the
  * environment and the problem, and returns what that call returns: the
  * value is read from the problem, or from what free_workspace() has kept,
  * for the copy of the problem has none.
  * @{ */

 int sol_stat( void ) const;

 int sol_info( int * method , int * type , int * pfeas , int * dfeas ) const;

 int sol_objval( double * value ) const;

 int sol_bestobjval( double * value ) const;

 int sol_x( double * x , int begin , int end ) const;

 /// as sol_x(), but of the solution of the pool new_var_solution() is on
 int cur_x( double * x , int begin , int end ) const;

 int sol_pi( double * pi , int begin , int end ) const;

 int sol_dj( double * dj , int begin , int end ) const;

 /** @} ---------------------------------------------------------------- */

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
  * to CPLEX with the function CPXcopyquad(). */
 void generate_qobj_matrix( std::vector< int > & qmatbeg ,
			  std::vector< int > & qmatcnt ,
			  std::vector< int > & qmatind ,
			  std::vector< double > & qmatval );

 /** Create the structures used to provide the quadratic matrix for the
 * constraint of index row to CPLEX. */
 void generate_qcon_matrix( std::vector< int > & qidx1 ,
			  std::vector< int > & qidx2 ,
			  std::vector< double > & qcoeff ,
        Index row ,
        bool lin_null );

 /// as generate_qcon_matrix() for a row, from the entries \p qmat of Q
 /** The coefficients are those of \p qmat if \p lin_null, else their
  * opposites, as in \f$ v - x^\top Q x \f$. */
 static void qcon_triplets( const std::map< mat_indices , double > & qmat ,
                            std::vector< int > & qidx1 ,
                            std::vector< int > & qidx2 ,
                            std::vector< double > & qcoeff , bool lin_null );

 /// the dual of the quadratic row with no linear part of index row
 /** CPLEX gives no dual of a quadratic constraint, but its dual slack, which
  * is the multiplier times the gradient of the constraint at the solution
  * \p x_sol (auxiliary columns included): the multiplier is read on the
  * component of the gradient largest in absolute value, the constraint
  * being taken from CPLEX [see CPXgetqconstr()], as the quadratic part of
  * the matrix-based representation is gone after the load. */
 double evaluate_dual_qcon( Index row ,
                            const std::vector< double > & x_sol );


/*--------------------------------------------------------------------------*/
 /// tells the factory how to know whether CPLEX and its license are there
 /** With MILPSolver_CPLEX_RUNTIME the library of CPLEX is opened when the
  * first CPXMILPSolver is constructed [see CPXMILPSolverAPI.h]; otherwise
  * it is linked, and always there. Solver::has_Solver() says whether the
  * library can be opened and an environment of CPLEX, where the license
  * is checked, opened [see SMSpp_set_usable()], which it asks once for
  * the process. */

 static void static_initialization( void );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( CPXMILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* CPXMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------------ End File CPXMILPSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
