/*--------------------------------------------------------------------------*/
/*--------------------------- File GRBMILPSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the GRBMILPSolver class.
 *
 * GRBMILPSolver implements a general purpose solver that is able to tackle a
 * MI-QCQP problem expressed by a Block using Gurobi Optimizer. Only supports
 * Gurobi versions >= 11.0.0.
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

#ifndef __GRBMILPSOLVER_H
 #define __GRBMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>
#include <exception>
#include <map>
#include <mutex>
#include <tuple>
#include <unordered_map>

#include "MILPRelaxationSolver.h"

// the parameters of Gurobi, those of the version of its header, or with
// MILPSolver_GUROBI_RUNTIME, where the library of Gurobi is opened when it
// is used [see GRBMILPSolverAPI.h], those of the most recent version that
// GRBMILPSolver supports, which has those of all the others
#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#if MILPSolver_GUROBI_RUNTIME
 typedef struct _GRBenv GRBenv;
 typedef struct _GRBmodel GRBmodel;
 #define GRBMILPSolver_PARS GRB1400
#else
 #include <gurobi_c.h>
 #define GRBMILPSolver_PARS BOOST_PP_CAT( BOOST_PP_CAT( BOOST_PP_CAT( \
         GRB , GRB_VERSION_MAJOR ) , GRB_VERSION_MINOR ) , \
         GRB_VERSION_TECHNICAL )
#endif
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( GRBMILPSolver_PARS , _defs.h ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it {

 class LinearFunction;  // forward declaration of LinearFunction

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS GRBMILPSolver ------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving MILP problems via Gurobi
/** The GRBMILPSolver class derives from MILPSolver and extends the
 * base class to solve MILP problems using Gurobi.
 *
 * The GRBMILPSolver can be registered to any kind of Block (assuming that
 * it contains a MILP formulation) and it uses the base class functionalities
 * to build a matricial representation of a MILP problem, then it solves it
 * using Gurobi through its Callable Library. Moreover, it implements the
 * interface that MILPSolver provides for processing modifications.
 *
 * The main logic is in compute(). This method copies the vectors that describe
 * the LP problem into a Gurobi environment, it processes the modifications and
 * then solves the problem.
 * get_var_solution() retrieves the values of the variables from Gurobi, saves
 * them into the Block variables and evaluates the objective function.
 *
 * Besides the parameters of MILPSolver, the user can include in the
 * configuration all the parameters supported by GRBsetintparam(),
 * GRBsetdblparam() and GRBsetstrparam(), under their names in GUROBI, e.g.,
 * Method, Threads or BarConvTol (see the Gurobi reference manual for all of
 * them). The parameters of Solver that GUROBI has a counterpart of are
 * mapped onto it:
 *
 * - intMaxIter    = NodeLimit, the nodes of the branch-and-bound, hence of
 *                   no effect on an LP
 * - intMaxSol     = SolutionLimit, which stops the search once that many
 *                   feasible solutions have been found
 * - intMaxThread  = Threads
 * - intLogVerb    = LogToConsole
 * - dblMaxTime    = TimeLimit
 * - dblRelAcc     = MIPGap
 * - dblAbsAcc     = MIPGapAbs
 * - dblRAccSol    = PoolGap
 * - dblAAccSol    = PoolGapAbs
 * - dblFAccSol    = FeasibilityTol
 * - dblIntFeasTol = IntFeasTol
 *
 * while dblUpCutOff and dblLwCutOff stop a MIP solve from the callback as
 * soon as the bound or the incumbent of the search reaches them, and on an
 * LP the one the dual simplex certifies is given to GUROBI as its Cutoff
 * [see set_lp_cutoff()]. The solutions of the pool of GUROBI are not read
 * back: only the best one is written in the Block.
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
 * With the defaults of Method and Threads, GUROBI usually solves an LP by
 * its nondeterministic concurrent method, whose result may change from run
 * to run with the load of the machine: when the optimum is not unique, the
 * optimal solution returned (hence, e.g., the subgradient that a
 * Lagrangian dual gets from it) is not always the same. Setting
 * intMaxThread to 1, or Method to 4 (the deterministic concurrent method),
 * makes the solves reproducible. */

class GRBMILPSolver : public MILPRelaxationSolver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name public types of GRBMILPSolver
 * @{ */

 /// enum for integer parameters
 enum int_par_type_GRBS {
  // note: intCutSepPar has moved to MILPSolver base (enum int_par_type_MILP)
  intFirstGUROBIPar = intLastAlgParMRS ,   ///< first Gurobi int/long parameter
  /// first allowed new int parameter for derived classes
  intLastAlgParGRBS = intFirstGUROBIPar + GRB_NUM_INT_PARS
  };

 /// enum for double parameters
 enum dbl_par_type_GRBS {
  /// first Gurobi double parameter
  dblFirstGUROBIPar = dblLastAlgParMRS,
  /// first allowed new double parameter for derived classes
  dblLastAlgParGRBS = dblFirstGUROBIPar + GRB_NUM_DBL_PARS
  };

 /// enum for string parameters
 enum str_par_type_GRBS {
  /// first Gurobi string parameter
  strFirstGUROBIPar = strLastAlgParMRS,
  /// first allowed new string parameter for derived classes
  strLastAlgParGRBS = strFirstGUROBIPar + GRB_NUM_STR_PARS
  };

 /// enum for vector-of-int parameters
 enum vint_par_type_GRBS {
  /// indices of separation Configurations in the "Configuration DB"
  vintCutSepCfgInd = vintLastAlgParMILP ,
  /// first allowed new vector-of-iint parameter for derived classes
  vintLastAlgParGRBS
  };

 /// enum for vector-of-string parameters
 enum cstr_par_type_GRBS {
 /// filenames to define the "Configuration DB"
  vstrConfigDBFName = vstrLastAlgParMILP ,
  /// first allowed new vector-of-string parameter for derived classes
  vstrLastAlgParGRBS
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

 GRBMILPSolver( void );

 ~GRBMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Methods derived from base classes
 * @{ */

 // note: the public compute() entry point is inherited from MILPSolver;
 // GRBMILPSolver implements only the Gurobi-specific solve in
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
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the primal solution of the last compute(), by column [see
 /// MILPSolver::get_col_solution()]
 void get_col_solution( std::vector< double > & x ) override;

 /// the basis of the last optimal solve of a continuous model
 /** A MILPSolverState with the VBasis of the variables and the CBasis of the
  * linear constraints of the model of GUROBI (auxiliary variables
  * included), nullptr if the last solve has not ended optimal with a basis
  * (say, a MIP, or a barrier without crossover). */

 [[nodiscard]] State * get_State( void ) const override;

 /// the basis the next solve of a continuous model starts from
 /** A MILPSolverState of a GRBMILPSolver, which the next solve gives
  * GUROBI whatever has changed since the last one [see restore_basis()];
  * any other State is ignored. A basis is only used by the simplex method:
  * on a QP, whose default method is the barrier, Method has to be 0 or 1
  * for it to matter. */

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

 /* The following methods provide access to dual information of the
 *  current solution. A certificate of infeasibility or of unboundedness
 *  is there whenever the model has one, the solve that finds the model
 *  infeasible or unbounded being followed by the one that computes it
 *  [see compute_certificate()], which the first of has_dual_direction(),
 *  get_dual_direction(), has_var_direction() and get_var_direction()
 *  that is called runs [see ensure_certificate()]; these methods answer
 *  false when GUROBI has none to give.
 */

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

 /// clears the Gurobi environment
 void clear_problem( unsigned int what ) override;

 /// loads the problem into Gurobi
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
 /** Set the "int" parameters specific of GRBMILPSolver, together with the
  * parameters of MILPSolver that GRBMILPSolver actually "listens to" and all
  * parameters supported by Gurobi:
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
  *   ComputeConfig has been applied starts with 0.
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
 /** Set the vector-of-int parameters specific of GRBMILPSolver:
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
 /** Set the vector-of-string parameters specific of GRBMILPSolver :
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
  * par as a Gurobi parameter. */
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
  * par as a Gurobi parameter. */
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
  * par as a Gurobi parameter. */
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
  * par as a Gurobi parameter. */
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
  * par as a Gurobi parameter. */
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
 /** The implementation of Gurobi "generic" callback, which is used to check
  * for having reached prescribed upper/lower bounds and for user cuts / lazy
  * constraint separation, just calls this method.
  *
  * IMPORTANT NOTE: Gurobi has a different stance than SMS++ on dynamic
  *                 Constraint, in the sense that those that are added inside
  * a callback are not permanently added to the formulation and may be
  * discarded whole. In contrast, for SMS++ dynamic Constraint are
  * first-class citizens of the formulation. To reconcile this two different
  * viewpoints,
  *
  *     THE Modification ADDING DYNAMIC Constraint ARE *NOT* REMOVED FROM
  *     THE QUEUE OF ACTIVE Modification
  *
  * As a result, when Gurobi terminates and gets re-solved (if ever), the
  * dynamic Constraint will be properly added to the formulation. This is
  * consistent with the view that Modification happening when the Solver is
  * running must not *necessarily* be immediately acted upon by changing the
  * model that the Solver is solving.
  *
  * The method throws nothing, since it is called by Gurobi: an exception of
  * the separation (or of Gurobi) is kept, the method returns nonzero, so
  * that Gurobi stops, and the exception is thrown again by compute() once
  * GRBoptimize() has returned. */

 int callback( GRBmodel *model , void *cbdata , int where ) noexcept;

 /// returns the current best solution for the problem when the callback is
 /// set.
 OFValue get_bestsol_callback( void );

 /// returns the current best bound for the problem when the callback is set
 OFValue get_bestbound_callback( void );
 
/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// Gurobi back-end solve, called by MILPSolver::compute()
 /** Performs the actual Gurobi optimisation. Locking, Modification
  * processing and the LP cut-separation loop (intRelaxIntVars == 2) are
  * all handled by MILPSolver::compute(). */

 int guts_of_compute( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// answers compute() from the optimal basis of the last solve, if it can
 /** The last solve of an LP that has ended optimal has left its solution,
  * its basis and the bounds it was solved with [see keep_basis()], which
  * MILPSolver::move_basis() moves to the bounds now, with one GRBFSolve()
  * on the factorization GUROBI has and the tolerances FeasibilityTol and
  * OptimalityTol [see intCertifyBasis]. Since GRBupdatemodel() discards
  * the factorization, the new bounds are those of
  * MILPSolver::problem_bounds(), and the model digests them only after
  * GRBFSolve(); keep_basis() keeps a basis only if the bounds of the model
  * are those, and in the space of the columns and the rows of the Block,
  * the auxiliary column of a ranged row standing for the row. A
  * Modification that adds an auxiliary column (a row that becomes ranged
  * or free) leaves the basis unused. GUROBI itself is not
  * called: the solution, optimal or stopped by the cutoff, is answered by
  * the attributes kept until the next solve, as after free_workspace(),
  * and the next call needs a new solve. It answers nothing (kUnEval) with
  * intFreeWorkspace, whose copy of the model has no factorization. */

 int certify_bounds( void ) override;

/*--------------------------------------------------------------------------*/
 /// gives the back-end the limit out of the estimate of the optimal value
 /** The limit [see MILPSolver::set_objective_limit()] becomes the Cutoff
  * parameter of GUROBI, without the constant of the objective, which GUROBI
  * lacks. Returns false if a limit is set already that is not weaker. */

 bool set_objective_limit( double limit ) override;

 /// gives back the limit that set_objective_limit() has changed
 void reset_objective_limit( void ) override;

/*--------------------------------------------------------------------------*/
 /// solves once more without the presolve a model ended sub-optimal
 /** The barrier may end a continuous model short of optimality
  * (GRB_SUBOPTIMAL) on what the presolve has left of it, typically a badly
  * scaled QP, which the same model without the presolve does not meet: with
  * \p set == true the Presolve parameter is set to 0 for one more solve, if
  * it is not 0 already, and with \p set == false it is given back [see
  * MILPSolver::low_precision_retry()]. The basis, if any, is kept. */

 bool low_precision_retry( bool set ) override;

/*--------------------------------------------------------------------------*/
 /// the gap of a sub-optimal solution of a continuous model
 /** The difference between the value of the solution and the dual value
  * that compute_low_precision_dual() has given it, NaN if none [see
  * MILPSolver::low_precision_gap()]. */

 double low_precision_gap( void ) override;

/*--------------------------------------------------------------------------*/
 /// the dual value of a sub-optimal solution of a continuous model
 /** For a continuous model that GUROBI has ended GRB_SUBOPTIMAL, with no
  * quadratic row, SOS or general constraint, the value
  * \f[ f( x ) + \pi^\top ( b - A x ) + \sum_j \min_{l_j \leq y_j \leq
  * u_j} \{ z_j ( y_j - x_j ) + \frac{h_j}{2} ( y_j - x_j )^2 \} \f]
  * of the minimization (the objective with its sign otherwise), out of the
  * solution x and the multipliers \f$ \pi \f$ GUROBI gives, each set to 0
  * if its sign does not fit the sense of its row, with
  * \f$ z = \nabla f( x ) - A^\top \pi \f$ and h the diagonal of the
  * Hessian of f if this is diagonal, 0 otherwise: it is
  * \f$ \min_{l \leq y \leq u} L( y , \pi ) \f$ for a diagonal f, a
  * lower bound on it otherwise, hence a bound on the optimal value whatever
  * x and \f$ \pi \f$ are. A column with no bound on the side z_j points
  * to, where that minimum is - infinity, counts
  * \f$ - | z_j | \max \{ 1 , | x_j | \} \f$ instead, the dual
  * infeasibility at the scale of the solution, as the barrier leaves some
  * on thousands of free columns of a solve that ends optimal too: the
  * value is then a measure of how far the solution is from optimal, which
  * is a bound only up to that infeasibility, as the value of an optimal
  * solve is one only up to the tolerances. It is kept without
  * constant_value in #f_lowprec_dual, the gap in #f_lowprec_gap, both NaN
  * if the solve does not have them; computed once, after the solve [see
  * guts_of_compute()]. */

 void compute_low_precision_dual( void );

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
/** @name Methods for modifying the constructed Gurobi problem
 *
 *  These methods implement the "Modification interface" of MILPSolver, so
 *  that all Modification are applied to the Gurobi formulation.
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

 /// the costs are written in the solver by the Obj attribute [see
 /// set_linear_objective()]
 bool can_write_obj_coefs( void ) override { return( true ); }

 /// the reserved rows and columns are written by GRBchgcoeffs() and by the
 /// attributes of the rows and of the columns [see
 /// MILPSolver::reserved_slots()]
 /** A reserved row is born, as any free row of GUROBI, the equality
  * \f$ a^\top x + s = 0 \f$ with a free slack \f$ s \f$ [see
  * make_free_row()]; with a finite rhs it is \f$ a^\top x \leq b \f$,
  * the slack fixed at 0. */
 bool can_write_reserved_slots( void ) override { return( true ); }

 void set_reserved_coefs( const std::vector< int > & rows ,
			  const std::vector< int > & cols ,
			  const std::vector< double > & vals ) override;

 void set_reserved_rhs( const std::vector< int > & rows ,
			const std::vector< double > & rhs ) override;

 void set_reserved_col_bounds( const std::vector< int > & cols ,
			       const std::vector< double > & lb ,
			       const std::vector< double > & ub ) override;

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

 /// adds the whole column of each of the given Variable in one operation
 /** A column that the "abstract" representation describes as one new
  * ColVariable plus one coefficient change per row is here, for all the
  * columns of all the groups together, one GRBaddvars(), one
  * GRBchgcoeffs() and one GRBsetdblattrlist(): the entries are read from
  * the sub-Modification of the groups, exactly as the handlers read them
  * one by one [see MILPSolver::add_columns()]. */

 bool add_columns( const std::vector< Variable * > & vars ,
           const std::vector< const GroupModification * > & gmods ) override;

 /// removes the whole column of each of the given Variable in one operation
 /** Deleting a column takes its coefficients away with it, so the rows it
  * appears in are not touched at all, which is what the group would
  * otherwise ask for one row at a time [see MILPSolver::remove_columns()]. */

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

 /// changes the linear coefficients of a whole group in one operation
 /** The entries of the rows go out with one GRBchgcoeffs() and those of the
  * Objective with one GRBsetdblattrlist(); for the Objective the old value
  * of each column, which a change is a delta on, is read once for the whole
  * group rather than once per Modification, and the deltas of a column that
  * the group touches more than once are summed [see
  * MILPSolver::change_coefficients()]. */

 bool change_coefficients(
               const std::vector< const FunctionMod * > & mods ) override;

 /// writes the bounds of a whole group in one operation
 /** One GRBsetdblattrlist() for the lower bounds and one for the upper ones,
  * with the value of each of them computed exactly as it is when the
  * Modification arrive one by one [see MILPSolver::change_bounds()]. */

 bool change_bounds(
        const std::vector< const OneVarConstraintMod * > & mods ) override;

 /// one GRBsetdblattrlist() per bound for a whole set of fixings
 /** Fixing a column is writing its two bounds, hence a batch of them is two
   * calls, each naming a column once with the last state the batch gives
   * it; a batch carrying a change of integrality is refused [see
   * MILPSolver::change_variables()]. */

 bool change_variables(
             const std::vector< const VariableMod * > & mods ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the sides of a whole group of rows in one operation
 /** One GRBsetcharattrlist() for the senses and one GRBsetdblattrlist() for
  * the right-hand sides. A row that is ranged, or that the change would make
  * ranged, is not written here: GUROBI has no range sense to set on an
  * existing row and models it with an auxiliary column, so the whole group
  * goes back to the one-by-one path, which knows how to do that [see
  * const_modification()]. */

 bool change_sides(
        const std::vector< const RowConstraintMod * > & mods ) override;

 /// adds a single new dynamic FRowConstraint
 void add_dynamic_constraint( const FRowConstraint * con ) override;

 /// batch-adds a sequence of new dynamic FRowConstraints
 /** Override the default loop implementation by routing the whole
  * batch through a single GRBaddconstrs call. Ranged rows (which
  * require GRBaddrangeconstr and the bookkeeping in
  * map_rng_con_aux_var) are filtered out of the batch and added one
  * by one via the base add_dynamic_constraint fallback, mirroring the
  * single-row code path. */

 void add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons ) override;

 /// adds a single new dynamic bound (OneVarConstraint)
 void add_dynamic_bound( const OneVarConstraint * con ) override;

 /// adds a single new dynamic ColVariable
 void add_dynamic_variable( const ColVariable * var ) override;

 /// adds the given dynamic ColVariable with one call
 void add_dynamic_variables(
            const std::vector< const ColVariable * > & vars ) override;

 /// removes a single dynamic FRowConstraint
 void remove_dynamic_constraint( const FRowConstraint * con ) override;

 /// removes the given dynamic FRowConstraint, with one update
 void remove_dynamic_constraints(
            const std::vector< const FRowConstraint * > & cons ) override;

 /// removes a single dynamic ColVariable
 void remove_dynamic_variable( const ColVariable * var ) override;

 /// removes the given dynamic ColVariable, leaving the update to the first
 /// read [see grb_col()]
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
 /// maps a Solver integer parameter into a Gurobi one
 /** Maps the Solver integer parameter \p par into a Gurobi one;
  * returns a string with the Gurobi parameter name */
 std::string grb_int_par_map( idx_type par ) const;
 
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// maps a Solver double parameter into a Gurobi one (or 0)
 std::string grb_dbl_par_map( idx_type par ) const;

/*--------------------------------------------------------------------------*/
 /// the model with all the pending changes digested by GUROBI
 /** GUROBI shows an attribute query the model as of the last
  * GRBupdatemodel(), so anything that reads the model back has to go
  * through this rather than through \p model: changing the model only
  * records that there is something to digest, and the update is done here,
  * once, when it is actually needed.
  *
  * The other half of the bargain is that EVERY method changing the model
  * has to say so by setting f_model_dirty, since nothing else does it for
  * it, and that a method reading the model back in the middle of its own
  * changes has to set it again afterwards, because the read consumes the
  * mark. Until the model is updated, GUROBI takes the indices of the
  * model before the deletions queued since: a deleted column keeps its
  * index, while the dictionaries forget it at once, hence every column
  * index given to GUROBI goes through grb_col(), and the update is left
  * to the first read like any other change [see remove_dynamic_variables()].
  * The rows are deleted with an update on the spot, once for all those of
  * the Modification that remove rows one after the other [see
  * remove_dynamic_constraints()]. Rows and columns are
  * added without an update, since GUROBI (with its default UpdateMode)
  * takes them at once for any further change, and the index of a new
  * column is counted rather than read [see num_cols()]. */
 GRBmodel * updated_model( void ) const;

/*--------------------------------------------------------------------------*/
 /// updates the model, whether or not it has changes, and clears the marks
 /** The pending deletions of columns are cleared with the marks [see
  * f_del_shift]. Returns the status of GRBupdatemodel(). */
 int update_now( void ) const;

/*--------------------------------------------------------------------------*/
 /// updates the model if rows or columns have been added since the last
 /// update, as a deletion has to see them
 void sync_additions( void );

/*--------------------------------------------------------------------------*/
 /// the number of columns, those added since the last update included
 /** GUROBI shows the number of columns as of the last update, to which
  * those added since are summed [see f_new_cols] and from which those
  * deleted since are subtracted [see f_del_shift]. */
 int num_cols( void ) const;

/*--------------------------------------------------------------------------*/
 /// records the column about to be added and returns its index
 /** To be called right before the GUROBI call adding a single column, or a
  * ranged row with its slack: the column is the last one, its cost is 0,
  * and it is recorded in f_pending_obj, so that its coefficient can be read
  * and changed without updating the model. The index returned is that of
  * the model after the update, as all those of the dictionaries are [see
  * grb_col()]. */
 int new_col( void );

/*--------------------------------------------------------------------------*/
 /// the GUROBI index of column j until the next update
 /** The column indices of the dictionaries, of map_rng_con_aux_var and of
  * the methods of this class are those of the model after the update,
  * while until then GUROBI takes those of the model before the deletions
  * queued since [see f_del_shift]: this maps the former to the latter,
  * Inf< int >() into itself, and is the identity if no deletion is
  * pending. To be applied to every column index right before the GUROBI
  * call that takes it; an index of the model after the update does not
  * change with the update, hence it can be computed at any time. */
 int grb_col( int j ) const;

 /// grb_col() on each of the n indices in j, in place
 void grb_cols( int n , int * j ) const;

/*--------------------------------------------------------------------------*/
 /// an attribute of the solution, from the model or from what was kept
 /** The attributes of the solution of the last solve: those that the model
  * has, or those kept when the workspace was freed, for the copy of the
  * model has none [see free_workspace()]. The returned
  * value is that of the GUROBI call it stands for. */

 int sol_int_attr( const char * name , int * value ) const;

 int sol_dbl_attr( const char * name , double * value ) const;

 int sol_dbl_attrarray( const char * name , int first , int len ,
                        double * values ) const;

/*--------------------------------------------------------------------------*/
 /// keeps the solution and the basis, and replaces the model by a copy
 /** Called after each solve of a continuous model ending optimal or
  * stopped by the cutoff: the attributes of the solution that GUROBI has
  * (at the cutoff the duals, and no primal solution) and the basis are
  * kept, and the model is replaced by a copy of itself, with no workspace,
  * since the one GUROBI keeps after a solve takes several times the memory
  * of the model and the next solve, which starts from the kept basis, does
  * not need it. If GUROBI cannot copy the model, nothing changes. */

 void free_workspace( void );

/*--------------------------------------------------------------------------*/
 /// gives the model the basis of the last optimal solve, in two cases
 /** The basis is kept after each optimal solve, and by free_workspace(),
  * and it is given back only (i) after free_workspace(), whose copy of the
  * model has no basis, and (ii) if the quadratic objective has changed
  * since the solve, alone or together with anything else: GRBaddqpterms()
  * drops the basis, and the next solve of a QP would start from scratch
  * [see f_q_changed]. After a change of the linear data alone GUROBI
  * starts better from the state it has kept: on a degenerate QP the
  * statuses alone lead to another optimum within the tolerances than the
  * one GUROBI reaches, and a method iterating on the solutions may stall
  * on it. A row or a column added since gets the status of a basic row or
  * of a column at a finite bound (superbasic if it has none), which is how
  * GUROBI warm starts after the same change to a model it has kept; a row
  * or a column deleted since leaves the basis with it [see basis_del()],
  * and a row whose slack is nonbasic, or a column that is basic, leaves it
  * with one basic status more or less than it had: the slacks of the last
  * rows make the count up, and if they cannot, or the model has fewer rows
  * or columns than the basis, GUROBI starts from its own state. A basis
  * given by put_State() is given back whatever has changed [see
  * f_basis_given]. */

 void restore_basis( void );

 /// takes the deleted rows or columns out of the basis kept
 /** \p del are the indices, sorted, of the linear rows (if \p rows) or of
  * the columns (else) deleted, in the model as it is, or is to be after the
  * update, when the basis is that of the model then: an index beyond the
  * basis is that of a row or a column added since, which the basis does
  * not have yet [see restore_basis()]; the change of the count of basic
  * statuses is recorded [see f_basis_excess]. */

 void basis_del( const std::vector< int > & del , bool rows );

/*--------------------------------------------------------------------------*/
 /// GRBaddqpterms() on one term, skipped when the change is null
 /** GUROBI drops the simplex basis whenever the quadratic part of the
  * objective is touched, even by a null change, and the next solve starts
  * from scratch; a change of the linear coefficients alone keeps it, hence
  * a null change of a quadratic coefficient is not passed on, and any other
  * is recorded [see f_q_changed]. */

 void add_qp_term( int i , int j , double delta );

 /// GRBaddqpterms() on all the nonzero terms in one call
 /** The terms ( \p i[ h ] , \p j[ h ] , \p delta[ h ] ), with the columns
  * of MILPSolver, which are turned into those of GUROBI [see grb_col()];
  * the null changes are dropped, as in add_qp_term(), and the three
  * vectors are overwritten. */

 void add_qp_terms( std::vector< int > & i , std::vector< int > & j ,
                    std::vector< double > & delta );

/*--------------------------------------------------------------------------*/
 /// optimizes the model, in a new environment if the license refuses it
 /** Optimizes the model, repeating the call while the license service
  * refuses it; if it is still refused at the end of the patience, the
  * session of the environment is taken to be lost (a session can be
  * refused for good, e.g., with status 10032, while a new one is granted at
  * once), and the model is moved to a new environment [see
  * move_to_new_env()] and optimized once more, the start of the new
  * environment and the new solve taking together no more than the time
  * limit of the model has left. The simplex and barrier iterations are
  * added to iter; returns the GUROBI error code. */

 int optimize_model( long & iter );

/*--------------------------------------------------------------------------*/
 /// moves the model to a new environment
 /** Copies the model into a new environment, which is made unless another
  * GRBMILPSolver has already made one since this one got its own, with all
  * the parameters of the model, the callback and the name, and frees the
  * old model, which loses its solution and its basis; the old environment
  * goes when no model lives in it any more [see f_env_users]. Returns
  * false, and leaves the model where it was, if the new environment cannot
  * be started within limit seconds [see start_env()] or the model cannot be
  * copied. */

 bool move_to_new_env( double limit = 1e100 );

/*--------------------------------------------------------------------------*/
 /// optimizes a continuous model, with the barrier after intIPMFallback
 /** Optimizes the model as optimize() does, but if intIPMFallback is
  * positive and the method is not the barrier already, the simplex is
  * stopped after that many iterations (or at IterationLimit, if smaller)
  * and, if it is intIPMFallback that stopped it, the model is solved again
  * by the barrier, with the crossover of the default; Method and
  * IterationLimit are then restored. Returns the GUROBI error code. */

 int optimize_ipm_fallback( void );

/*--------------------------------------------------------------------------*/
 /// the objective coefficients of the given columns, read in one call
 /** Reads the linear coefficient of the Objective for each of the given
  * columns [see grb_col()], in one call: a coefficient that has to be
  * changed by a delta has to be read first. GUROBI shows the coefficients
  * as of the last update, over which those written since are laid [see
  * f_pending_obj], so that a stream of changes to the Objective, each
  * reading what it changes, costs no update. A column added since the last
  * update has no coefficient GUROBI can show, so its zero cost is recorded
  * there as soon as it is added [see new_col()], and it is never read from
  * the model. */

 void get_obj_coefficients( std::vector< int > & idxs ,
                            std::vector< double > & vals ) const;

/*--------------------------------------------------------------------------*/
 /// writes the objective coefficients of the given columns
 /** Every linear coefficient of the Objective is written by this, which
  * records it in f_pending_obj until the next update; the indices are
  * those of the model after the update [see grb_col()]. Only the
  * coefficients that change are written. */

 void set_obj_coefficients( int n , const int * idxs , const double * vals );

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 GRBenv * env; ///< Gurobi environment, shared by all the GRBMILPSolver
 /**< Every environment is a session of the licence and a round trip to the
  * licence service, so one per Solver does not scale: a decomposition with
  * one component per Solver asks for as many sessions as there are
  * components, and the service starts refusing them (status 10022, measured
  * at around 700 components) well before the memory or the time do. The
  * environment is therefore one for the whole process, created when the
  * first GRBMILPSolver is built and released when the last one goes [see
  * f_env_users]. What a Solver must keep to itself, i.e., the parameters,
  * lives in the environment of its own model, which GUROBI gives each model
  * as a copy [see apply_env_parameters()]. */
 GRBmodel * model;   ///< Gurobi LP problem

 /// the parameters set on this Solver, to be given to its model
 /**< A parameter can be set before the model exists; the environment being
  * shared, it cannot wait there, for every other Solver would be given it,
  * so it waits here and reaches the model as soon as that is created [see
  * apply_env_parameters()]. */
 std::map< std::string , int > f_int_pars;
 std::map< std::string , double > f_dbl_pars;
 std::map< std::string , std::string > f_str_pars;

 /// true if the model has changes GUROBI has not digested yet
 mutable bool f_model_dirty = false;

 /// the objective coefficients written since the last update, by GUROBI
 /// column before the update [see grb_col()]
 mutable std::unordered_map< int , double > f_pending_obj;

 /// the number of columns added since the last update
 mutable int f_new_cols = 0;

 /// the number of rows added since the last update
 mutable int f_new_rows = 0;

 /// d_i - i for the GUROBI columns d_0 < d_1 < ... deleted since the last
 /// update, numbered as before it [see grb_col()]
 mutable std::vector< int > f_del_shift;

 /// a_i - i for the GUROBI columns a_0 < a_1 < ... of the slacks of the
 /// ranged rows, valid if f_aux_valid
 mutable std::vector< int > f_aux_shift;
 mutable bool f_aux_valid = false;

 bool f_callback_set;  // true if the callback has been set

 double f_saved_cutoff = 0;        ///< Cutoff before set_lp_cutoff()
 int f_saved_method = -1;          ///< Method before set_lp_cutoff()
 int f_saved_presolve = -1;        ///< Presolve before set_lp_cutoff()
 double f_saved_est_limit = 0;     ///< Cutoff before set_objective_limit()

 /// the attributes of the solution kept by free_workspace()
 /**< Valid until the model is changed or solved again, which is when GUROBI
  * discards the solution of a model it keeps [see updated_model()]. */
 struct KeptSolution {
  bool valid = false;
  int status = 0;
  int solcount = 0;
  double objval = 0;
  int objbound_err = 0;  ///< the GUROBI error asking ObjBound, if any
  double objbound = 0;
  double runtime = 0;
  double nodecount = 0;
  std::vector< double > x;   ///< X
  std::vector< double > rc;  ///< RC
  std::vector< double > pi;  ///< Pi
  };
 mutable KeptSolution f_kept;

 /// for each basic variable of f_cert, -1 if it is the slack of a row whose
 /// column is \f$ - e_i \f$, the coefficient \f$ \alpha \f$ if it is the
 /// auxiliary column of a ranged row [see MILPSolver::slack_row()], 1
 /// otherwise [see logical_sign()]
 std::vector< double > f_cert_tau;

 /// the GUROBI column of each column of f_cert, i.e., of the Block
 std::vector< int > f_cert_gcol;

 /// the GUROBI column of the auxiliary variable of each row of f_cert, -1 if
 /// it has none, and its coefficient in the row [see map_rng_con_aux_var]
 std::vector< int > f_cert_aux;
 std::vector< double > f_cert_alpha;

 /// the reduced costs of all the GUROBI columns in the solve of f_cert
 std::vector< double > f_cert_rc;

 /// the auxiliary columns of the model in the solve of f_cert
 std::size_t f_cert_naux = 0;

 /// the sign of the column of the slack of a row, by its sense
 std::map< char , double > f_logical_sign;
 /// the GUROBI status of the last solve if its certificate is to come
 /** GRB_INFEASIBLE, GRB_INF_OR_UNBD or GRB_UNBOUNDED after a compute() that
  * finds a continuous model infeasible or unbounded, until the certificate
  * is asked for [see ensure_certificate()], 0 otherwise; a change of the
  * model clears it [see updated_model()]. */
 mutable int f_cert_status = 0;

 /// the seconds of the compute() that has set f_cert_status
 double f_cert_spent = 0;

 /// the dual value of a sub-optimal solve [see compute_low_precision_dual()]
 double f_lowprec_dual = std::numeric_limits< double >::quiet_NaN();

 /// the gap of a sub-optimal solve [see compute_low_precision_dual()]
 double f_lowprec_gap = std::numeric_limits< double >::quiet_NaN();

 /// the Presolve parameter that low_precision_retry() has changed, if >= 0
 int f_lowprec_presolve = -1;

 /// the basis of the last optimal solve, until the next one
 std::vector< int > f_vbasis;
 std::vector< int > f_cbasis;

 /// the basic statuses the deletions have left in f_vbasis and f_cbasis
 /**< The number of basic statuses less the number of linear rows, less the
  * same for the basis as it was kept [see basis_del()], which
  * restore_basis() brings back to 0. */
 int f_basis_excess = 0;

 /// true if free_workspace() has replaced the model since the last solve
 bool f_basis_lost = false;

 /// true if the basis has been given by put_State() since the last solve
 /**< Such a basis is that of another node of a search (say, the father of
  * the node of the next solve, after a jump of the exploration), from which
  * the next solve has to start whatever has changed, rather than from the
  * state GUROBI has kept of the last solve [see restore_basis()]. */
 bool f_basis_given = false;

 /// true if the quadratic objective has changed since the last solve
 bool f_q_changed = false;

 /// how many GRBMILPSolver are using each environment
 /**< The shared environment and those that it has replaced [see
  * move_to_new_env()] while some model still lives in them; each one is
  * freed when its count drops to zero. */
 static std::map< GRBenv * , unsigned int > f_env_users;

 /// the shared environment itself, and the lock that guards its life
 static GRBenv * f_shared_env;
 static std::mutex f_env_mutex;

 /// a new environment, started with the patience of GRBenvTrials
 /** The attempts stop when the next wait would end beyond limit seconds
  * from the call. Returns nullptr, with the GUROBI error code in status, if
  * it cannot be created or started. */
 static GRBenv * start_env( int & status , double limit = 1e100 );

 /// one user less of the given environment, freed if it was the last one
 static void release_env( GRBenv * e );

/*--------------------------------------------------------------------------*/
 /// gives the model of this Solver the parameters this Solver was given
 /** The environment being shared, a parameter cannot wait there for the
  * model to be created: it waits in f_int_pars, f_dbl_pars and f_str_pars
  * and this gives all of them to the environment of the model, together with
  * the one the class sets on its own (the log, which stays off).
  * Called right after the model is created. */

 void apply_env_parameters( void );

/*--------------------------------------------------------------------------*/
 /// solves the model again so that its certificate is available
 /** GUROBI computes the certificate of infeasibility or of unboundedness
  * only when INFUNBDINFO is set before the solve, and setting it on every
  * solve is not free: the model gives up the reductions that parameter
  * disables whether or not anyone will ask for a certificate, and on 13.0
  * a model that the dual simplex solves with INFUNBDINFO on is answered
  * "optimal" although it is unbounded (12.0 answers it correctly, with
  * every method). The status of the model is therefore decided by a solve
  * that leaves the parameter alone, and this re-solves the models that
  * turn out to be infeasible or unbounded, which are the only ones that
  * have a certificate, with the parameter on and, for an unbounded one,
  * with the primal simplex, which is the method that gives the ray.
  * @param m_status the GUROBI status the model has been found to have. */

 void compute_certificate( int m_status );

/*--------------------------------------------------------------------------*/
 /// keeps the solution and the basis of an optimal LP [see f_cert]
 /** Called at the end of the solve of a continuous model: f_cert is filled
  * if intCertifyBasis is positive, intFreeWorkspace is not, and the model
  * is an LP with no quadratic part, no SOS and no general constraint,
  * solved to optimality with a basis and a factorization of it [see
  * GRBgetBasisHead()]; it is emptied otherwise. f_cert has the columns
  * and the rows of the Block, as MILPSolver::move_basis() wants: the rows
  * by their activity, the right-hand side less the slack, and a ranged row,
  * which GUROBI writes as an equality with an auxiliary column [see
  * map_rng_con_aux_var], with the sides and the status that this column
  * gives it [see MILPSolver::slack_row()]. The basis is kept only if the
  * bounds and the sides of the model are those that
  * MILPSolver::problem_bounds() reads in the Block (the sides up to the
  * rounding of the auxiliary columns), and if the slack of no equality
  * with an auxiliary column is basic. */

 void keep_basis( int m_status );

/*--------------------------------------------------------------------------*/
 /// the sign of the column of the slack of rows of the given sense
 /** The column that GRBFSolve() has for the slack of a row of sense
  * \p sense is \f$ \tau e_i \f$: \f$ \tau \f$ is found once per sense,
  * as the entry of \f$ B^{-1} e_i \f$ on the position \p k of the slack of
  * the basic row \p i, and kept [see f_logical_sign]. Returns 0 if it is
  * neither 1 nor -1. */

 double logical_sign( char sense , int i , int k );

/*--------------------------------------------------------------------------*/
 /// runs compute_certificate() if the last solve awaits it
 /** The certificate is asked for by the methods that give it (e.g.,
  * has_dual_direction()), which call this first, and not by compute(): a
  * caller that only reads the status of an infeasible or unbounded model,
  * as a BundleSolver does with its master problem, does without a solve
  * that may take as long as the one that found the status. The solve is
  * run once after the compute() that has found the status [see
  * f_cert_status], unless the model has changed since, and it is given
  * what that compute() had left of dblMaxTime [see
  * MILPSolver::time_left()]. */

 void ensure_certificate( void );

/*--------------------------------------------------------------------------*/
 /// gives a continuous model the cutoff of this Solver, if any
 /** The cutoff on the bound that the dual simplex certifies, i.e.,
  * dblUpCutOff of a minimization and dblLwCutOff of a maximization, becomes
  * the Cutoff parameter of GUROBI, the method the dual simplex and the
  * presolve off, since a presolved model stopped at the cutoff gives no
  * dual solution of the original one: when the
  * dual objective passes it the solve stops, with status GRB_CUTOFF, with
  * the cutoff as the bound and the dual solution it has, which is feasible
  * and gives, say, a valid Benders cut. Returns whether it did, in which
  * case reset_lp_cutoff() gives back the Cutoff, the method and the
  * presolve there were.
  * The other cutoff of each sense asks for a primal solution good enough,
  * which is not what the dual simplex gives, and it is left alone. */

 bool set_lp_cutoff( void );

 /// gives back the parameters set_lp_cutoff() has changed
 void reset_lp_cutoff( void );

 // note: CutSepPar is now an inherited member of MILPSolver base

 /** vector containing the indices of the Configuration for the various
  * user cuts / lazy constraints separations in the "Configuration DB" */
 std::vector< int > CutSepCfgInd;

 /** vector containing the filenames used to load of the Configuration of
  * the "Configuration DB" */
 std::vector< std::string > ConfigDBFName;

 /// the "Configuration DB" istself
 std::vector< Configuration * > v_ConfigDB;

 /// the callback that runs in this thread
 /** The data and the status of the call are kept per thread, together with
  * the GRBMILPSolver whose callback it is: the methods that ask Gurobi
  * about the current node (say, get_lb() from a separation) use them only
  * if they are theirs. The record of an enclosing call (the callback of
  * another GRBMILPSolver, solving inside a separation) is restored when the
  * call ends [see callback()]. */
 struct CallbackFrame {
  const GRBMILPSolver * who = nullptr;  ///< whose callback it is
  void * cbdata = nullptr;              ///< its data
  int where = 0;                        ///< its status
  };

 static thread_local CallbackFrame f_cb_frame;
 ///< the callback that runs in this thread, if any

 /// the data of the callback of this GRBMILPSolver in this thread
 void * cb_data( void ) const {
  return( f_cb_frame.who == this ? f_cb_frame.cbdata : nullptr );
  }

 /// the status of the callback of this GRBMILPSolver in this thread
 int cb_where( void ) const {
  return( f_cb_frame.who == this ? f_cb_frame.where : 0 );
  }

 /// the mutex to ensure that Gurobi threads do not overstep in the callback
 /** Since Gurobi is multi-threaded, lock()-ing the Block with the f_id of
  * GRBMILPSolver is not enough to prevent concurrent access to it. This is
  * an issue in che callback(), in particular when user cuts / lazy
  * constraints separation is required, and therefore 1) a solution has to
  * be written in the Variable, 2) generate_dynamic_constraints() has to be
  * called, which may cause the addition of new dynamic Constraint to the
  * Block. Thus, GRBMILPSolver will use this mutex to ensure mutual exclusion
  * of the GUROBI threads for the critical sections of the callback(). */
 std::mutex f_callback_mutex;

 std::atomic< bool > f_cb_failed{ false };
 ///< true if callback() has caught an exception, kept in f_cb_exception

 std::exception_ptr f_cb_exception;
 ///< the first exception caught by callback(), thrown again by compute()

 int guts_of_callback( GRBmodel * model , void * cbdata , int where );
 ///< the body of callback(), which may throw

 /* Unlike SMS++, Gurobi handles ranged constraints adding an auxiliary
  * variable to the model. Thus, it is important to map exactly the indices
  * of the ranged constraints of the model with the indices of those
  * corresponding variables. To do so, we will use a vector of pair
  * ( idx_rng_con , idx_aux_var ) which will be constantly updated if the
  * model changes; idx_rng_con is the index of the linear row of Gurobi
  * [see grb_index_of_linear_constraint()], which skips the quadratic rows
  * that have none. It is important to note that indices corresponding to
  * static constraints cannot change. Thus, due to the fact that in SMS++
  * static constraints are added before dynamic ones, an int element will
  * point to the last static ranged constraint added (default -1 if no
  * static ranged constraint are used in the model) for computational
  * reasons.
  * 
  *   IMPORTANT NOTE: this vector will be automatically sorted in ascending
  *                   order both by idx_rng_con and by idx_aux_var. In fact,
  *                   when adding a new ranged constraint, Gurobi add both
  *                   constraint and auxiliary variable at the end of the
  *                   model. Thus, the new couple ( idx_rng_con , idx_aux_var )
  *                   will have values greater than the previously added ones. 
  * 
  *   IMPORTANT NOTE2: Gurobi does not add auxiliary variables until
  *                   GRBupdatemodel() is called. Since we only call it at
  *                   the end of the loading phase, we assume that all
  *                   auxiliary ranged variables are located in the last
  *                   columns of the Gurobi matrix.
  */
 // the vector of pair ( ranged constraint - axiliary variable )
 std::vector<std::pair < int , int >> map_rng_con_aux_var;

 /// the quadratic constraint of GUROBI of each row, -1 if linear
 /** A row \f$ q x + x^\top Q x \f$ with \f$ Q \neq 0 \f$ is one quadratic
  * constraint of GUROBI, with its linear part, and no linear row [see
  * grb_add_qrow()]; a row of a (D)QuadFunction with \f$ Q = 0 \f$ is a
  * linear row. The vector is as long as the rows, or empty if no row has
  * been quadratic. */
 std::vector< int > grb_qcon;

 /// the rows that are quadratic constraints of GUROBI, in increasing order
 std::vector< int > grb_qrows;

 /// the quadratic rows that are ranged, in increasing order
 /** Such a row has two quadratic constraints, that of the left-hand side
  * first, and its dual is the sum of theirs [see grb_add_qrow()]. */
 std::vector< int > grb_qranged;

 /// the number of quadratic constraints of GUROBI
 int grb_nqcon = 0;

 /// true if row i is a quadratic constraint
 /** After load_problem() the base representation, q_part included, is gone
  * [see MILPSolver::clear_problem()], and what is left is this. */
 bool is_quad_row( int i ) const {
  return( ( i < int( grb_qcon.size() ) ) && ( grb_qcon[ i ] != -1 ) );
  }

 /// the quadratic row \p row given to GUROBI
 /** Its linear part \p lind , \p lval and its \f$ Q \f$ \p q are in the
  * columns of MILPSolver [see MILPSolver::read_quad_row()], its sides in
  * \p sense, \p rhs and \p rng as MILPSolver has them [see
  * MILPSolver::read_row_sides()]; it becomes the last quadratic constraint
  * of GUROBI, or the last two if it is ranged [see grb_qranged], GUROBI
  * taking the side \f$ \ell \leq q x + x^\top Q x \f$, nonconvex for a
  * convex \f$ Q \f$, as it takes any nonconvex row. Refuses the problem
  * [see MILPSolver::refuse()], throwing std::invalid_argument, if GUROBI
  * refuses the row. */
 void grb_add_qrow( int row , const std::vector< int > & lind ,
                    const std::vector< double > & lval ,
                    const std::map< mat_indices , double > & q , char sense ,
                    double rhs , double rng , const char * name = nullptr );

 /// the sense, the right-hand side and the range of the quadratic row \p con
 /** As MILPSolver::read_row_sides() gives them, for grb_add_qrow(). */
 [[nodiscard]] std::tuple< char , double , double > grb_quad_sides(
                                        const FRowConstraint & con ) const;

 /// the index of the linear row of GUROBI of the linear row \p i
 /** The quadratic rows have none [see grb_add_qrow()]. */
 [[nodiscard]] int grb_linear_row( int i ) const {
  return( i - int( std::lower_bound( grb_qrows.begin() , grb_qrows.end() ,
                                     i ) - grb_qrows.begin() ) );
  }

 /// the quadratic rows are taken, and added and removed in place
 /** A quadratic row is a quadratic constraint of GUROBI, with no column of
  * its own [see grb_add_qrow()]: adding or removing one, or a row or a
  * column while there are some, changes nothing else. */
 bool takes_quad_rows( void ) const override { return( true ); }

 /// \p x, of the columns of MILPSolver, out of \p xg, of those of GUROBI
 /** These are the columns of MILPSolver with the slacks of the ranged rows
  * among them [see map_rng_con_aux_var]. */
 void grb_to_cols( const std::vector< double > & xg ,
                   std::vector< double > & x ) const;

 /// the sense of GUROBI of the sense \p s of MILPSolver
 static char grb_sense( char s );

 // last static ranged constraint added
 int last_static_rng_con;

 // functions to retrieve actual idx of variable considering auxiliary ones
 int grb_index_of_variable( const ColVariable * var ) const;

 int grb_index_of_variable( const int old_idx ) const;

 // function to retrieve actual idx of dynamic variable considering
 // auxiliary ones
 int grb_index_of_dynamic_variable( const ColVariable * var ) const; 

 // function to retrieve actual idx of constraint. In GUROBI indices of
 // linear and quadratic constraint are disjoint, so we need to retrieve
 // the actual index based on the type of constraint.
 int grb_index_of_linear_constraint( const FRowConstraint * con ) const;

 /// tells whether a row of MILPSolver, given its sense and rhs, is free
 /** A row with no finite side, as a relaxed one, is 'L' with rhs + Inf or
  * 'G' with rhs - Inf [see MILPSolver]. */
 static bool is_free_row( char sense , double rhs ) {
  return( ( ( sense == 'L' ) && ( rhs == Inf< double >() ) ) ||
          ( ( sense == 'G' ) && ( rhs == -Inf< double >() ) ) );
  }

 /// makes the linear row index of the GUROBI model free
 /** The row becomes the equality a'x + s = 0 with a free slack s, the one
  * of the row if it is ranged and a new one otherwise, recorded in
  * map_rng_con_aux_var as the slack of a ranged row: the row keeps its
  * index, binds nothing and has dual value 0, while a'x <= GRB_INFINITY
  * would be a row whose right-hand side of 1e100 makes a warm re-solve
  * after a change of the coefficients end in numerical trouble. A side
  * that becomes finite again gives the slack back its bounds [see
  * const_modification()]. */
 void make_free_row( int index );
 
 /** @name Handling of Gurobi parameters
  *
  * The following maps are used to keep a relationship between SMS++ parameter
  * system and Gurobi parameters. This allows us to use Gurobi parameters
  * (See Gurobi Parameters Reference Manual from IBM) as they were SMS++
  * parameters with the same names, for example in configuration files.
  *
  * Note: since SMS++ does not support long parameters, both int and
  *       long Gurobi parameters are handled as SMS++ int parameters.
  * @{ */

 const static std::array< std::string , GRB_NUM_INT_PARS >
  SMSpp_to_GUROBI_int_pars;
 const static std::array< std::string , GRB_NUM_DBL_PARS >
  SMSpp_to_GUROBI_dbl_pars;
 const static std::array< std::string , GRB_NUM_STR_PARS >
  SMSpp_to_GUROBI_str_pars;

 const static std::array< std::pair< std::string , int > , GRB_NUM_INT_PARS >
  GUROBI_to_SMSpp_int_pars;
 const static std::array< std::pair< std::string , int > , GRB_NUM_DBL_PARS >
  GUROBI_to_SMSpp_dbl_pars;
 const static std::array< std::pair< std::string , int > , GRB_NUM_STR_PARS >
  GUROBI_to_SMSpp_str_pars;

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 double UpCutOff;  ///< externally set upper cutoff to terminate
 double LwCutOff;  ///< externally set lower cutoff to terminate
 
/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /** Returns the SMS++ status corresponding to the given
  * Gurobi status returned by GRBgetstat() in case of a LP/QP,
  * or by GRBgetsubstat() in case of a subproblem of a MIP. */
 static int decode_model_status( int status );

 /** Returns the SMS++ status corresponding to the given
  * Gurobi error returned by GRBmipopt(), GRBlpopt() or GRBqpopt(). */
 static int decode_grb_error( int error );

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


/*--------------------------------------------------------------------------*/
 /// tells the factory how to know whether Gurobi and its license are there
 /** With MILPSolver_GUROBI_RUNTIME the library of Gurobi is opened when
  * the first GRBMILPSolver is constructed [see GRBMILPSolverAPI.h];
  * otherwise it is linked, and always there. Solver::has_Solver() says
  * whether the library can be opened and the shared environment started,
  * the latter being where the license is checked out [see
  * SMSpp_set_usable()]: the environment it starts is kept for the
  * GRBMILPSolver that come next, and one that cannot be started is not
  * asked again in the same process, the license service having been
  * waited for as the constructor waits [see start_env()]. */

 static void static_initialization( void );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( GRBMILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* GRBMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------------ End File GRBMILPSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
