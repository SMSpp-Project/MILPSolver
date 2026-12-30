/*--------------------------------------------------------------------------*/
/*------------------------- File MOSEKMILPSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the MOSEKMILPSolver class, which implements the
 * MILPSolver interface for Mixed-Integer Linear and convex Quadratic
 * Programs using the Optimizer API for C of MOSEK. Only supports MOSEK
 * versions >= 11.0.1.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __MOSEKMILPSOLVER_H
 #define __MOSEKMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <map>

#include <tuple>

#include <mutex>

#include <mosek.h>

#include "MILPRelaxationSolver.h"

// Include the proper MOSEK parameter mapping
#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( BOOST_PP_CAT( BOOST_PP_CAT( \
         BOOST_PP_CAT( MOSEK , MSK_VERSION_MAJOR ) , MSK_VERSION_MINOR ) , \
         MSK_VERSION_REVISION ) , _defs.h ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it {

 class LinearFunction;  // forward declaration of LinearFunction

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS MOSEKMILPSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving MILP and convex MIQP problems via MOSEK
/** The MOSEKMILPSolver class derives from MILPSolver and extends the base
 * class to solve, using the Optimizer API for C of MOSEK, the problems with
 * linear or convex quadratic constraints and a linear or convex quadratic
 * objective, with or without integer Variable, i.e., LP, QP, QCQP and their
 * mixed-integer versions.
 *
 * The MOSEKMILPSolver can be registered to any kind of Block (assuming that
 * it contains such a formulation): it uses the base class to build the
 * matricial representation of the problem, which it gives to a task of
 * MOSEK, and then it implements the interface that MILPSolver provides for
 * processing the Modification on the task itself. The bounds of the
 * columns, the sides of the rows, the linear costs, the coefficients of the
 * matrix, the integrality of the columns, the addition and the removal of
 * rows and columns and the terms of the quadratic objective are all changed
 * in place, with the call of MOSEK that does it; a task changed in place
 * keeps its last basic solution, which the simplex algorithms of MOSEK use
 * to start the next solve from (MOSEK solves an LP with its interior point
 * algorithm unless MSK_IPAR_OPTIMIZER says otherwise, and that one does not
 * start from a basis).
 *
 * MOSEK has no range sense to emulate: each row and each column has a
 * bound key and two sides, hence a ranged row, a free row and an empty
 * range are given to it as they are. A quadratic objective
 * \f$ c^\top x + \frac{1}{2} x^\top Q x \f$ is given to MOSEK as the lower
 * triangle of \f$ Q \f$, which MOSEK only takes as a whole: the
 * Modification change a copy of it, which is given to MOSEK before the next
 * solve. A non-convex \f$ Q \f$ makes the solve fail, MOSEK being a convex
 * solver.
 *
 * A row with a quadratic Function (a QuadFunction or a DQuadFunction),
 * \f$ l \leq a^\top x + x^\top Q x \leq u \f$, is given to MOSEK with its
 * linear part in the matrix and the lower triangle of \f$ 2 Q \f$ as its
 * quadratic part; MOSEK takes it only if it is convex, i.e., \f$ Q \f$
 * positive semidefinite with \f$ l = - \infty \f$ (or negative
 * semidefinite with \f$ u = + \infty \f$), and the solve fails otherwise.
 * As in MILPSolver, a problem with quadratic rows is loaded again when rows
 * or columns come or go. Semi-continuous and semi-integer columns are not
 * supported: load_problem() throws std::invalid_argument if the Block has
 * any. MOSEK has no callback through
 * which user cuts or lazy constraints can be given to the branch-and-bound,
 * hence a MIP solve with intCutSepPar asking for separation throws
 * std::invalid_argument as well; with intRelaxIntVars == 2 the separation
 * loop of MILPSolver::compute() works as for any other :MILPSolver, since
 * it only needs LP solves.
 *
 * A solve that ends with an infeasible or an unbounded problem leaves, if
 * the problem is continuous, the certificate MOSEK computes along with the
 * status, which get_dual_direction() and get_var_direction() write in the
 * Block: no second solve is needed to have it.
 *
 * The interior point of MOSEK may stop on slow progress (MSK_RES_TRM_STALL)
 * when what it has is already an answer, typically the certificate of an
 * infeasible or an unbounded problem, which is then taken as such. A
 * continuous problem whose interior point solution has an unknown status
 * after a stall, a numerical problem or too many setbacks is kLowPrecision
 * if that solution is nearly primal feasible [see near_primal()]: its
 * primal part is offered, and its dual part is not, the dual being what
 * fails to converge in such a stall. Any other stall with no certificate
 * and no solution is kError. On the master problems of
 * a bundle that are unbounded, a stall of the second kind is avoided by
 * relaxing the tolerance of the certificates of a QP
 * (MSK_DPAR_INTPNT_QO_TOL_INFEAS, e.g., 1e-8). A problem with a
 * ConeConstraint, or with quadratic rows, is solved by the conic interior
 * point, whose tolerances are the MSK_DPAR_INTPNT_CO_TOL_* ones, the
 * MSK_DPAR_INTPNT_QO_TOL_* being ignored; on small conic problems that the
 * presolve leaves nearly empty, the interior point may stall, which
 * MSK_IPAR_PRESOLVE_USE = MSK_PRESOLVE_MODE_OFF avoids.
 *
 * Besides the parameters of MILPSolver, the user can include in the
 * configuration all the parameters of MOSEK, with their symbolic names (say,
 * MSK_IPAR_OPTIMIZER or MSK_DPAR_INTPNT_TOL_REL_GAP) as the names of the
 * int, double and string parameters of SMS++: they are listed by a tool
 * of MILPSolver/tools out of the version of MOSEK being compiled against
 * [see set_par( idx_type , int )]. Each int parameter of MOSEK is also a
 * string parameter of the same name, whose value is the symbolic one of
 * MOSEK (say, MSK_OPTIMIZER_DUAL_SIMPLEX for MSK_IPAR_OPTIMIZER), so that a
 * configuration need not know the numbers, which change from a version of
 * MOSEK to the next. The parameters of Solver that MOSEK has a counterpart
 * of are mapped onto it:
 *
 * - intMaxIter    = MSK_IPAR_MIO_MAX_NUM_BRANCHES
 * - intMaxSol     = MSK_IPAR_MIO_MAX_NUM_SOLUTIONS
 * - intMaxThread  = MSK_IPAR_NUM_THREADS; a solve whose threads cannot be
 *                   created is made on one thread [see
 *                   MILPSolver::can_create_threads()], the pool of threads
 *                   of MOSEK ending the process when it cannot create one
 * - intLogVerb    = MSK_IPAR_LOG, the log being printed on std::cout only
 *                   if it is > 0, or on the file of strLogFileName
 * - dblMaxTime    = MSK_DPAR_OPTIMIZER_MAX_TIME
 * - dblRelAcc     = MSK_DPAR_MIO_TOL_REL_GAP
 * - dblAbsAcc     = MSK_DPAR_MIO_TOL_ABS_GAP
 * - dblFAccSol    = the primal feasibility tolerances of all the algorithms
 *                   of MOSEK, MSK_DPAR_INTPNT_TOL_PFEAS,
 *                   MSK_DPAR_INTPNT_QO_TOL_PFEAS,
 *                   MSK_DPAR_INTPNT_CO_TOL_PFEAS, MSK_DPAR_BASIS_TOL_X and
 *                   MSK_DPAR_MIO_TOL_FEAS, the first giving the value read
 * - dblIntFeasTol = MSK_DPAR_MIO_TOL_ABS_RELAX_INT
 *
 * while dblUpCutOff and dblLwCutOff stop a MIP solve from the callback of
 * MOSEK as soon as the bound or the incumbent of the search reaches them
 * [see MILPSolver::compute()].
 *
 * The environment of MOSEK, which holds the license once a solve has
 * checked it out, is one for the whole process, shared by all the
 * MOSEKMILPSolver, each of which has a task of its own; where the license
 * cannot be checked out, Solver::has_Solver() answers false for
 * MOSEKMILPSolver [see static_initialization()]. */

class MOSEKMILPSolver : public MILPRelaxationSolver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name public types of MOSEKMILPSolver
 * @{ */

 /// enum for integer parameters
 enum int_par_type_MOSEKS {
  intFirstMOSEKPar = intLastAlgParMRS ,   ///< first MOSEK int parameter
  /// first allowed new int parameter for derived classes
  intLastAlgParMOSEKS = intFirstMOSEKPar + MOSEK_NUM_INT_PARS
  };

 /// enum for double parameters
 enum dbl_par_type_MOSEKS {
  /// first MOSEK double parameter
  dblFirstMOSEKPar = dblLastAlgParMRS ,
  /// first allowed new double parameter for derived classes
  dblLastAlgParMOSEKS = dblFirstMOSEKPar + MOSEK_NUM_DBL_PARS
  };

 /// enum for string parameters
 enum str_par_type_MOSEKS {
  /// first MOSEK string parameter
  strFirstMOSEKPar = strLastAlgParMRS ,
  /// the symbolic value of the first MOSEK int parameter, by its name
  strFirstMOSEKSymPar = strFirstMOSEKPar + MOSEK_NUM_STR_PARS ,
  /// first allowed new string parameter for derived classes
  strLastAlgParMOSEKS = strFirstMOSEKSymPar + MOSEK_NUM_INT_PARS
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

 MOSEKMILPSolver( void );

 ~MOSEKMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Methods derived from base classes
 * @{ */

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

 /// tells whether an unbounded direction is available
 /** True if the last solve has found a continuous problem unbounded, and
  * MOSEK has given the primal ray certifying it. */
 bool has_var_direction( void ) override;

 /// writes the current unbounded direction in the Block
 void get_var_direction( Configuration * dirc = nullptr ) override;

 /// tells whether a dual solution is available
 /** True if the problem is continuous and the solution of MOSEK has a dual
  * part that MOSEK says feasible. */
 bool has_dual_solution( void ) override;

 /// tells whether the current dual solution is feasible
 bool is_dual_feasible( void ) override;

 /// writes the current dual solution in the Block
 /** The dual value of a row is the y of MOSEK and the reduced cost of a
  * column is its \f$ s_l^x - s_u^x \f$, which is \f$ c - A^\top y \f$ (plus
  * \f$ Q x \f$ on a QP) for both a minimization and a maximization, i.e.,
  * the convention of the other :MILPSolver [see
  * MILPSolver::write_dual_solution()]. */
 void get_dual_solution( Configuration * solc = nullptr ) override;

 /// tells whether a dual unbounded direction is available
 /** True if the last solve has found a continuous problem infeasible, and
  * MOSEK has given the certificate of it. */
 bool has_dual_direction( void ) override;

 /// writes the current dual unbounded direction in the Block
 /** The multipliers of the rows are the y of the certificate of MOSEK,
  * which has \f$ y_i \geq 0 \f$ on a row whose lower side is used and
  * \f$ y_i \leq 0 \f$ on one whose upper side is, as the Farkas
  * certificates of the other :MILPSolver; those of the columns are
  * \f$ - A^\top y \f$. MOSEK gives the certificate in the sign of the dual
  * of the problem as it is posed, opposite in a maximization: there all its
  * parts are taken with the opposite sign, so that the certificate is handed
  * to MILPSolver::write_dual_solution() as for a minimization, as the other
  * :MILPSolver do. The value of the certificate, \f$ (l^c)^\top s_l^c -
  * (u^c)^\top s_u^c + (l^x)^\top s_l^x - (u^x)^\top s_u^x \f$ over the
  * finite sides, which is positive whatever the sense, is recorded as well
  * [see MILPSolver::get_dual_direction_value()]. */
 void get_dual_direction( Configuration * dirc = nullptr ) override;

 /// writes the problem on the specified file
 /** The format is the one MOSEK associates with the extension of the file
  * (.lp, .mps, .opf, .ptf, .task, ...); a name without an extension is
  * written as an LP. A format that cannot hold a free or a ranged row, as
  * the LP one, gets the model without the free rows, which bind nothing,
  * and with each ranged row split in its two sides. */
 void write_lp( const std::string & filename ) override;

 /// returns the number of nodes used to solve a MIP
 [[nodiscard]] int get_nodes( void ) const override;

 /// clears the problem, both in MILPSolver and in the task of MOSEK
 void clear_problem( unsigned int what ) override;

 /// loads the problem into the task of MOSEK
 /** A ConeConstraint is an affine conic constraint of MOSEK, one per
  * ConeConstraint, whose affine expressions are rows of the matrix F of
  * the task. MOSEK takes no quadratic row together with them, and such a
  * problem is refused with std::invalid_argument before anything reaches
  * the task. */
 void load_problem( void ) override;

 /// MOSEK takes the four cones of ConeConstraint, in any valid dimension
 [[nodiscard]] bool supports_cone( const ConeConstraint & c ) const override {
  return( c.get_cone_kind() < ConeConstraint::eConeKindLast );
  }

 /// returns the number of nodes used to solve a MIP
 [[nodiscard]] int get_explored_nodes( void ) const override;

 /// returns the number of nodes of the search not yet explored
 [[nodiscard]] long get_left_nodes( void ) const override;

 /// returns true if a feasible solution is known
 [[nodiscard]] bool has_feasible_sol( void ) override;

 /// returns the time (in seconds) taken by the last solve
 [[nodiscard]] double get_runtime( void ) const override;

 /// gives MOSEK a starting solution of a MIP
 /** MOSEK takes one starting solution: only the first one is used, and a
  * warning is printed if there are more. A partial solution is completed
  * with the values of the last integer solution, or with 0 if there is
  * none, and MOSEK is asked to construct a solution out of the values of
  * the integer columns (MSK_IPAR_MIO_CONSTRUCT_SOL). */
 void add_mip_starts( std::vector< std::vector< int > > varidxs ,
                      std::vector< std::vector< double > > varvalues )
  override;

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

 /// sets an integer parameter with the given value
 /** Besides those of MILPSolver and those of Solver that are mapped onto a
  * parameter of MOSEK [see the class], every integer parameter of MOSEK
  * can be set with its symbolic name, e.g., MSK_IPAR_OPTIMIZER with the
  * value of the MSKoptimizertypee it has to take in the version of MOSEK
  * of the build, since the values of an enumeration may change from a
  * version to the other (MSK_OPTIMIZER_INTPNT is 4 in MOSEK 10 and 11, 6
  * in MOSEK 12). A value MOSEK refuses throws std::invalid_argument.
  *
  * intCutSepPar can be set, but a MIP solve asking for the separation of
  * user cuts or lazy constraints throws [see the class]. */
 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets a double parameter with the given value
 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets a string parameter with the given value
 void set_par( idx_type par , std::string && value ) override;

/*--------------------------------------------------------------------------*/
 /// returns the number of integer parameters
 [[nodiscard]] idx_type get_num_int_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of double parameters
 [[nodiscard]] idx_type get_num_dbl_par( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of string parameters
 [[nodiscard]] idx_type get_num_str_par( void ) const override;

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
  * par as a MOSEK parameter. */
 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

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
  * par as a MOSEK parameter. */
 [[nodiscard]] const std::string & get_str_par( idx_type par ) const override;

/*--------------------------------------------------------------------------*/
 /// returns the index of the int parameter with the specified name
 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the name of the int parameter with the specified index
 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/
 /// returns the index of the double parameter with the specified name
 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the name of the double parameter with the specified index
 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/
 /// returns the index of the string parameter with the specified name
 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the name of the string parameter with the specified index
 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/*--------------------------------------------------------------------------*/

 double up_cut_off( void ) const { return( UpCutOff ); }

 double lw_cut_off( void ) const { return( LwCutOff ); }

/*--------------------------------------------------------------------------*/
 /// the callback of MOSEK, implemented as a method of the class
 /** Called by MOSEK during a MIP solve, only when a cutoff is set: it stops
  * the solve as soon as the bound of the search reaches dblUpCutOff (when
  * minimizing; dblLwCutOff when maximizing) or the incumbent reaches
  * dblLwCutOff (dblUpCutOff), returning nonzero. */
 int callback( MSKcallbackcodee caller , const MSKrealt * douinf ,
               const MSKint32t * intinf );

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 /// the column tau, with ConeConstraint and a quadratic Objective, after
 /// those of MILPRelaxationSolver
 /** One column [see f_tau] if the Block has a ConeConstraint and an
  * Objective that is a QuadFunction or a DQuadFunction with some Variable,
  * none otherwise. */
 std::pair< int , int > reserved_slots( void ) override;

 /// the shifts of the diagonal of a refused Hessian [see guts_of_compute()]
 /** A convex quadratic objective whose Hessian is singular, e.g., the
  * Gram matrix X X^T of more samples than features, may be refused by the
  * check of convexity of MOSEK, whose Cholesky factorization takes the
  * rounding for a negative eigenvalue, and which no parameter turns off
  * (MOSEK 12 at least). Then the model is solved again with the diagonal of
  * the Hessian shifted by these multiples of its largest absolute entry, one
  * after the other until MOSEK takes it, and the Hessian goes back to what
  * it was at the next solve. The solution is that of the shifted model, and
  * its value has the term of the shift, which these multiples keep below
  * the tolerances of the interior point method. */
 static constexpr std::array< double , 3 > HessianShift = { 1e-12 , 1e-10 ,
                                                             1e-8 };

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// MOSEK back-end solve, called by MILPSolver::compute()
 int guts_of_compute( void ) override;

/*--------------------------------------------------------------------------*/
/** @name Methods for modifying the problem in the task of MOSEK
 *
 *  These methods implement the "Modification interface" of MILPSolver, so
 *  that all Modification are applied to the task of MOSEK.
 *  @{ */

 /// handles a Variable Modification
 void var_modification( const VariableMod * mod ) override;

 /// handles an Objective Modification
 void objective_modification( const ObjectiveMod * mod ) override;

 /// handles a Constraint Modification
 void const_modification( const ConstraintMod * mod ) override;

 /// the sides of a quadratic row are those of a linear one in MOSEK
 bool nonlinear_row_sides_in_place( void ) const override
 {
  return( true );
  }

 /// the quadratic rows are taken, and added and removed in place
 /** A quadratic row is a row of the task with its quadratic part
  * (MSK_putqconk()), and adding or removing one, or a row or a column while
  * there are some, changes nothing else; a quadratic row is refused while
  * there are ConeConstraint, as at the load [see load_problem()]. */
 bool takes_quad_rows( void ) const override { return( true ); }

 /// handles a bound (OneVarConstraint) Modification
 void bound_modification( const OneVarConstraintMod * mod ) override;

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

 /// adds the whole column of each of the given Variable in one operation
 /** One MSK_appendvars() for all the columns, one MSK_putaijlist() for
  * their entries and one MSK_putclist() for their costs, the entries being
  * read from the sub-Modification of the groups [see
  * MILPSolver::add_columns()]. */
 bool add_columns( const std::vector< Variable * > & vars ,
           const std::vector< const GroupModification * > & gmods ) override;

 /// removes the whole column of each of the given Variable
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
 /** One MSK_putaijlist() for the entries of the rows and one MSK_putclist()
  * for the costs, the old value of each cost being read once for the whole
  * group [see MILPSolver::change_coefficients()]. */
 bool change_coefficients(
               const std::vector< const FunctionMod * > & mods ) override;

 /// writes the bounds of a whole group in one MSK_putvarboundlist()
 bool change_bounds(
        const std::vector< const OneVarConstraintMod * > & mods ) override;

 /// one MSK_putvarboundlist() for a whole set of fixings
 /** A batch carrying a change of integrality is refused [see
  * MILPSolver::change_variables()]. */
 bool change_variables(
             const std::vector< const VariableMod * > & mods ) override;

 /// writes the sides of a whole group of rows in one MSK_putconboundlist()
 bool change_sides(
        const std::vector< const RowConstraintMod * > & mods ) override;

 /// adds a single new dynamic FRowConstraint
 void add_dynamic_constraint( const FRowConstraint * con ) override;

 /// adds a sequence of new dynamic FRowConstraint in one operation
 void add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons ) override;

 /// adds a single new dynamic bound (OneVarConstraint)
 void add_dynamic_bound( const OneVarConstraint * con ) override;

 /// adds a single new dynamic ColVariable
 void add_dynamic_variable( const ColVariable * var ) override;

 /// adds the given dynamic ColVariable with one MSK_appendvars()
 void add_dynamic_variables(
            const std::vector< const ColVariable * > & vars ) override;

 /// removes a single dynamic FRowConstraint
 void remove_dynamic_constraint( const FRowConstraint * con ) override;

 /// removes the given dynamic FRowConstraint with one MSK_removecons()
 void remove_dynamic_constraints(
            const std::vector< const FRowConstraint * > & cons ) override;

 /// removes a single dynamic ColVariable
 void remove_dynamic_variable( const ColVariable * var ) override;

 /// removes the given dynamic ColVariable with one MSK_removevars()
 void remove_dynamic_variables(
            const std::vector< const ColVariable * > & vars ) override;

 /// removes a single dynamic bound (OneVarConstraint)
 void remove_dynamic_bound( const OneVarConstraint * con ) override;

 /// refuses a ConeConstraint added to a problem with quadratic rows
 void dynamic_modification( const BlockModAD * mod ) override;

 /// appends the ConeConstraint as affine conic constraints of the task
 /** An affine conic constraint and the rows of F of a removed
  * ConeConstraint are reused first [see release_cone()], new ones being
  * appended in one call. */
 void add_cones( const std::vector< int > & slots ) override;

 /// writes again F, g and the domain of the affine conic constraints
 void change_cones( const std::vector< int > & slots ) override;

 /// makes the affine conic constraint of a removed ConeConstraint void
 /** MOSEK cannot delete affine conic constraints nor rows of F: the
  * constraint gets the free domain, its rows of F are emptied and their g
  * zeroed, and both are kept for the next ConeConstraint added. */
 void release_cone( int slot ) override;

/** @} ---------------------------------------------------------------------*/
 /// the name of the MOSEK parameter a Solver integer parameter is mapped on
 /** Returns the empty string if there is none. */
 std::string msk_int_par_map( idx_type par ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the names of the MOSEK parameters a Solver double parameter is mapped on
 /** All of them are set to the value of the parameter, the first one gives
  * the value read; the vector is empty if there is none. */
 std::vector< std::string > msk_dbl_par_map( idx_type par ) const;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 MSKenv_t env;    ///< MOSEK environment, shared by all the MOSEKMILPSolver
 MSKtask_t task;  ///< the task of MOSEK holding the problem

 /// how many MOSEKMILPSolver are using the shared environment
 static unsigned int f_env_users;

 /// the shared environment itself, and the lock that guards its life
 static MSKenv_t f_shared_env;
 static std::mutex f_env_mutex;

 /// the solution of the task that the last solve has produced
 /** The integer one for a MIP, the basic one for an LP solved by a simplex
  * algorithm or by the interior point followed by the basis
  * identification, the interior point one otherwise [see
  * guts_of_compute()]. */
 MSKsoltypee f_soltype = MSK_SOL_ITR;

 /// true if the last solve left a nearly feasible primal [see has_primal()]
 bool f_near_primal = false;

 bool f_callback_set = false;  ///< true if the callback has been set

 /// the bound and the incumbent of the search, as seen by the callback
 double f_cb_bound;
 double f_cb_incumbent;

 /// the name of the file the log goes to, if any (strLogFileName)
 std::string f_log_file;

 /// the Hessian of the objective, one element per column of the model
 /** MOSEK only takes the quadratic part of the objective as a whole, so
  * this is the copy that every change is applied to before it is given
  * again [see pass_hessian()]. The element j holds the pairs ( i , value )
  * of column j with i >= j, ordered by i, i.e., the lower triangle with
  * the diagonal first; the elements follow the columns of the model as
  * they are added and removed, and so do the indices in the pairs. */
 std::vector< std::vector< std::pair< int , double > > > q_hessian;

 /// the number of nonzeros in q_hessian
 int q_hessian_nnz = 0;

 /// true if q_hessian has changed since it was last given to MOSEK
 bool f_hessian_changed = false;

 /// true if q_hessian is to be given to MOSEK as a whole
 bool f_hessian_full = false;

 /// the entries ( i , j ), i >= j, changed since q_hessian was given
 /** Meaningful only if f_hessian_full is false: a few changed entries are
  * given one by one rather than the whole Hessian [see pass_hessian()]. */
 std::vector< std::pair< int , int > > f_hessian_dirty;

 /** @name Handling of MOSEK parameters
  *
  * The following maps keep the relationship between the parameter system
  * of SMS++ and the parameters of MOSEK, which can therefore be used as if
  * they were SMS++ parameters with the same (symbolic) names, for example
  * in configuration files. They are generated by MILPSolver/tools/mosek_pars
  * for the version of MOSEK being compiled against.
  * @{ */

 const static std::array< std::string , MOSEK_NUM_INT_PARS >
  SMSpp_to_MOSEK_int_pars;
 const static std::array< std::string , MOSEK_NUM_DBL_PARS >
  SMSpp_to_MOSEK_dbl_pars;
 const static std::array< std::string , MOSEK_NUM_STR_PARS >
  SMSpp_to_MOSEK_str_pars;

 const static std::array< std::pair< std::string , int > ,
                          MOSEK_NUM_INT_PARS > MOSEK_to_SMSpp_int_pars;
 const static std::array< std::pair< std::string , int > ,
                          MOSEK_NUM_DBL_PARS > MOSEK_to_SMSpp_dbl_pars;
 const static std::array< std::pair< std::string , int > ,
                          MOSEK_NUM_STR_PARS > MOSEK_to_SMSpp_str_pars;

/** @} ---------------------------------------------------------------------*/

 /** @name The affine conic constraints of the ConeConstraint
  *
  * The task keeps every affine conic constraint (ACC) and every row of F
  * (AFE) ever appended, since MOSEK cannot delete them, and so does it with
  * the domains: those not used by a ConeConstraint are free, and are reused
  * before appending new ones, so that the task is bounded by the largest
  * number of ConeConstraint ever loaded at once.
  * @{ */

 std::vector< MSKint64t > v_slot_acc;  ///< the ACC of each slot, or -1

 /// the rows of F of each ACC of the task
 std::vector< std::vector< MSKint64t > > v_acc_afe;

 std::vector< MSKint64t > v_free_acc;  ///< the ACC not used by a cone

 std::vector< MSKint64t > v_free_afe;  ///< the rows of F not used

 /// the domain of each ( kind , dimension , parameter ) used so far
 std::map< std::tuple< int , MSKint64t , double > , MSKint64t > m_domain;

 /// the free domain of each dimension used so far
 std::map< MSKint64t , MSKint64t > m_free_domain;

 /* MOSEK takes no quadratic Objective together with ACC: with a
  * ConeConstraint, the diagonal quadratic part
  * \f$ \sum_j q_j x_j^2 \f$ of the Objective is written as one more
  * column \f$ \tau \f$, with cost s (1 for a minimization, -1 for a
  * maximization), and one rotated cone
  * \f$ ( \tau , 1/2 , \sqrt{ s q_1 } x_1 , \ldots ) \f$, i.e.,
  * \f$ \tau \geq \sum_j s q_j x_j^2 \f$, over the support of the
  * quadratic part [see load_problem()]. tau is the column reserved at
  * load_problem() [see reserved_slots()], among those after the static
  * ones, so that dynamic columns are added and removed with no index to
  * change. A removed column of the support leaves its row of F in the
  * cone, empty, and its position free for a column that gets a quadratic
  * term later; with no free position the cone grows by one row [see
  * add_to_tau()].
  * q_hessian is kept as without tau, and pass_hessian() writes the entries
  * of the cone instead of the Hessian. The cone is written balanced, as
  * \f$ ( \tau / r , r / 2 , \ldots ) \f$, which is the same set, with
  * \f$ r = \sqrt{ 2 \sum_j s q_j x_j^2 } \f$ at the values of the
  * ColVariable in the Block before each solve, i.e., at the previous
  * solution in a sequence of solves, so that the first two entries have
  * about the same size: with r = 1 and a large tau (say, 1e5) the interior
  * point of MOSEK may stall [see scale_tau()]. */

 int f_tau = -1;                     ///< the column of tau, -1 if none
 int f_tau_col0 = 0;                 ///< its reserved column, from
                                     ///< first_reserved_col()
 int f_tau_cols = 0;                 ///< 1 if tau is reserved, 0 if not
 MSKint64t f_tau_acc = -1;           ///< the ACC of tau
 std::vector< MSKint64t > f_tau_afe; ///< its rows: tau, 1/2, the support
 std::vector< int > f_tau_supp;      ///< the support, by column, -1 free
 std::vector< int > f_tau_free;      ///< the free positions of the support
 std::vector< int > f_tau_pos;       ///< position of a column in it, or -1
 int f_tau_neg = 0;                  ///< the j with s q_j < 0
 std::vector< double > f_tau_q;      ///< s q_j, by position in the support
 double f_tau_r = 1;                 ///< the balance r of the cone of tau

/** @} ---------------------------------------------------------------------*/

 double UpCutOff;  ///< externally set upper cutoff to terminate
 double LwCutOff;  ///< externally set lower cutoff to terminate

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /// throws std::runtime_error if r is an error of MOSEK, saying where
 void check( MSKrescodee r , const char * where ) const;

 /// the SMS++ status of the last solve, out of what MOSEK has returned
 /** kOK for an optimal solution, kInfeasible and kUnbounded for the
  * certificates, kStopTime and kStopIter for the limits. A solve stopped
  * on MSK_RES_TRM_STALL, MSK_RES_TRM_NUMERICAL_PROBLEM or
  * MSK_RES_TRM_MAX_NUM_SETBACKS with no certificate is kLowPrecision if
  * the solution has a usable primal part [see has_primal()], with an
  * unknown status too if it is the interior point solution of a
  * continuous problem that is nearly primal feasible [see near_primal()],
  * and kError otherwise; never kOK, unless MOSEK says optimal. */
 int decode_status( MSKrescodee r , MSKrescodee trm );

 /// the domain of MOSEK of the cone \p c, the free one if \p c is relaxed
 MSKint64t cone_domain( const ConeConstraint & c );

 /// makes every ACC of the task void and free [see release_cone()]
 void release_all_cones( void );

 /// \p k rows of F, free ones first, then appended, in \p rows
 void take_afes( MSKint64t k , std::vector< MSKint64t > & rows );

 /// an ACC of the task with \p k rows and the domain \p dom
 /** A free ACC is reused first, a new one appended otherwise. */
 MSKint64t take_acc( MSKint64t dom , const std::vector< MSKint64t > & rows );

 /// the column tau and its cone, if the problem needs them [see f_tau]
 void load_tau( void );

 /// writes the entries of the support in the cone of tau
 void pass_tau( void );

 /// puts column \p j in the support of the cone of tau [see f_tau]
 /** In a free position if there is one, in a new row of F otherwise, the
  * ACC taking the domain one larger; false if there is no cone of tau. */
 bool add_to_tau( int j );

 /// the columns \p del (sorted) of the task are gone: so are they in the
 /// support of the cone of tau, their positions becoming free
 void remove_tau_columns( const std::vector< int > & del );

 /// balances the cone of tau at the values of the ColVariable [see f_tau]
 /** r changes only if it moves by more than a factor 4, so that a sequence
  * of close solves keeps the task as it is. */
 void scale_tau( void );

 /// writes the ConeConstraint of \p slots in the task
 /** \p fresh tells that they have no ACC yet [see add_cones()]. */
 void put_cones( const std::vector< int > & slots , bool fresh );

 /// writes the duals of the ConeConstraint, of a solution or a certificate
 /** Writes - doty in each enforced ConeConstraint and zero in a relaxed
  * one; if \p dj is not nullptr, subtracts F^T doty from it and returns
  * g^T doty, which a certificate of infeasibility needs. */
 double get_cone_duals( std::vector< double > * dj );

 /// the solution status of f_soltype, MSK_SOL_STA_UNKNOWN if undefined
 MSKsolstae solution_status( void ) const;

 /// true if the solution f_soltype has a primal part that can be used
 /** That is, if MOSEK says it is feasible or optimal, or if its status is
  * unknown and decode_status() has found it nearly primal feasible at the
  * last solve [see f_near_primal]. */
 bool has_primal( void ) const;

 /// true if the interior point solution is nearly primal feasible
 /** For a continuous problem only: the largest primal violation of the
  * interior point solution [see MSK_getsolutioninfonew()], i.e., of the
  * rows, of the bounds and of the cones, is at most
  * \f$ \varepsilon_p \, \rho \, ( 1 + \| b \|_\infty ) \f$, with
  * \f$ \| b \|_\infty \f$ the largest finite bound of the rows and of
  * the columns and the constants of the affine expressions of the cones, as
  * MOSEK scales its own measure by the data and not by the iterate (which
  * diverges on an infeasible problem), and with
  * \f$ \varepsilon_p \f$ and \f$ \rho \f$ the primal feasibility
  * tolerance and the near-optimality factor of the class of the problem
  * that MOSEK solves: MSK_DPAR_INTPNT_CO_TOL_PFEAS and
  * MSK_DPAR_INTPNT_CO_TOL_NEAR_REL with an ACC or a quadratic row, the
  * MSK_DPAR_INTPNT_QO_TOL_* with a quadratic objective, the
  * MSK_DPAR_INTPNT_TOL_* otherwise. \f$ \rho \f$ is the factor by which
  * MOSEK multiplies its tolerances when it checks the last iterate of a
  * run that fails the strict ones. */
 bool near_primal( void ) const;

 /// the value of the solution f_soltype, constant_value comprised
 OFValue primal_value( void ) const;

 /// the bound of the search after a stopped MIP, none if there is none
 OFValue stopped_dual_bound( OFValue none ) const;

 /// the bound key of MOSEK for the two sides lo and up
 static MSKboundkeye bound_key( double lo , double up );

 /// the two sides of a row of the Block, as MOSEK takes them
 static std::array< double , 2 > row_sides( const FRowConstraint * con );

 /// sets the bounds of the column j of the task
 void put_var_bound( int j , const std::array< double , 2 > & bd );

 /// sets the bounds of a set of columns of the task in one call
 void put_var_bounds( const std::vector< int > & idx ,
                      const std::vector< std::array< double , 2 > > & bd );

 /// sets the sides of a set of rows of the task in one call
 void put_con_bounds( const std::vector< int > & idx ,
                      const std::vector< std::array< double , 2 > > & sd );

 /// the type of the column of var in the task
 MSKvariabletypee var_type( const ColVariable * var ) const;

 /// links the log of the task to std::cout or to f_log_file, or unlinks it
 void link_log( void );

 /// builds q_hessian out of the quadratic objective of MILPSolver
 void generate_qobj_hessian( void );

 /// adds delta to the entry ( i , j ) of the Hessian, removing it if zero
 void add_to_hessian( int i , int j , double delta );

 /// sets the entry ( i , j ) of the Hessian to value, zero meaning removed
 void set_hessian( int i , int j , double value );

 /// adds delta to the diagonal entry ( j , j ), a rounding residue being 0
 void add_to_diagonal( int j , double delta );

 /// records that the entry ( i , j ), i >= j, of the Hessian has changed
 void mark_hessian( int i , int j );

 /// removes every entry of the Hessian in the rows and columns idx but for
 /// the diagonal ones
 void zero_hessian_vars( std::vector< int > idx );

 /// the columns del (sorted) of the model are gone: so are they in Q
 void remove_hessian_columns( const std::vector< int > & del );

 /// gives q_hessian to MOSEK if it has changed
 void pass_hessian( void );

 /// changes the costs of the columns idx, adding val to them or setting them
 /** Changes the costs of the columns in idx in one call, reading the old ones
  * in one call as well if add is true. The indices need not be ordered, and
  * a column named twice gets the sum of its values if add is true and the
  * last one otherwise. If add and removal are both true, a finite result
  * is rounded to zero when its magnitude is at most
  * dblObjRemovalTol * max( 1 , abs( old cost ) , abs( summed delta ) ). */
 void change_obj_costs( std::vector< int > & idx ,
                        std::vector< double > & val ,
                        bool add , bool removal = false );

/*--------------------------------------------------------------------------*/
 /// tells the factory how to know whether the license of MOSEK is there
 /** MOSEK checks the license out at the first solve, not when a
  * MOSEKMILPSolver is constructed, hence a build where MOSEK is there but
  * its license is not would construct the Solver and then fail every
  * solve. Solver::has_Solver() checks the license out on the shared
  * environment, creating it if needed [see SMSpp_set_usable()], so that it
  * answers false where it cannot be; the environment is kept for the
  * MOSEKMILPSolver that come next, as their first solve would have done. */

 static void static_initialization( void );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( MOSEKMILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* MOSEKMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*----------------------- End File MOSEKMILPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
