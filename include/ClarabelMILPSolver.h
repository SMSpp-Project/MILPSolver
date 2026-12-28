/*--------------------------------------------------------------------------*/
/*------------------------ File ClarabelMILPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the ClarabelMILPSolver class, implementing the MILPSolver
 * interface for convex Quadratic Programs with linear constraints using the
 * interior-point solver Clarabel.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __CLARABELMILPSOLVER_H
 #define __CLARABELMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "MILPRelaxationSolver.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS ClarabelMILPSolver --------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving convex QP Blocks via the interior-point solver Clarabel
/** The ClarabelMILPSolver implements the MILPSolver interface using
 * Clarabel, an open-source interior-point solver for convex conic programs
 * based on a homogeneous embedding, here only used for the convex Quadratic
 * Programs
 *
 * \f[
 *   \min \{ \tfrac{1}{2} x^\top P x + q^\top x \,:\,
 *           A x + s = b \,,\, s \in \mathcal{K} \} \,,
 * \f]
 *
 * where \f$ P \f$ is sparse and only needs to be positive semidefinite (a
 * singular or zero \f$ P \f$, e.g., that of a Linear Program, is allowed),
 * and \f$ \mathcal{K} \f$ is the product of the zero cone, which holds the
 * equality constraints and the fixed variables, and of the nonnegative
 * orthant, which holds each finite side of the other constraints and of
 * the bounds as a row of its own (an infinite side giving no row). It is
 * registered in the Solver factory, hence it can be selected by name
 * ("ClarabelMILPSolver") in a BlockSolverConfig.
 *
 * Because of the homogeneous embedding, an unbounded problem is detected as
 * such (Clarabel says it is dual infeasible) rather than being run until
 * the iteration limit, and a singular P needs no regularization of the
 * problem, which makes Clarabel a candidate for the master problems of
 * bundle methods, whose Hessian is often singular and which are unbounded
 * in the first iterations if vertical cuts are present.
 *
 * The following restrictions apply:
 *
 * - quadratic constraints are not supported, and integer variables are only
 *   accepted if relaxed via intRelaxIntVars;
 *
 * - Clarabel has no warm start, and changing the loaded problem in place
 *   only covers the values of a fixed structure: the solver of Clarabel is
 *   kept between two solves, a Modification that changes the linear part
 *   of the Objective, the bounds of the variables or the sides of the rows
 *   is given to it as new \f$ q \f$ and \f$ b \f$ [see
 *   MILPSolver::updates_in_place()], unless a side gets or loses its
 *   finiteness or a constraint becomes or stops being an equality, and any
 *   other one has the problem loaded again whole from the Block [see
 *   MILPSolver::reload_on_modification()]; each solve starts from
 *   scratch, and the presolve of Clarabel, which would forbid the changes
 *   in place, is disabled (the infinite sides that it removes are not
 *   given to Clarabel anyway);
 *
 * - the value of the solution is computed from it rather than taken from
 *   Clarabel, and both get_lb() and get_ub() return it;
 *
 * - when Clarabel says that the problem is dual infeasible its primal
 *   variables are a ray x with P x = 0, q' x < 0 and A x in - K, which
 *   get_var_direction() writes in the Variable, and when it says that it is
 *   primal infeasible its dual variables are a Farkas certificate z with
 *   A' z = 0, b' z < 0 and z in the dual cone of K, which
 *   get_dual_direction() writes in the Constraint with the sign of the
 *   certificates of the other :MILPSolver; neither is given when Clarabel
 *   only says that the problem is almost infeasible.
 *
 * The method of Clarabel is described in P. J. Goulart, Y. Chen,
 * "Clarabel: an interior-point solver for conic programs with quadratic
 * objectives", Math. Program. Comput. 18(4), 2026, 1279-1361,
 * doi:10.1007/s12532-026-00320-7. */

class ClarabelMILPSolver : public MILPRelaxationSolver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types of ClarabelMILPSolver
 * @{ */

 /// public enum for the double algorithmic parameters
 /** Public enum describing the different algorithmic parameters of double
  * type that ClarabelMILPSolver has in addition to those of MILPSolver.
  * The value dblLastAlgParClarabel is provided so that the list can be
  * easily further extended by derived classes. Note that the tolerances on
  * the duality gap and on the residuals are the standard dblAbsAcc,
  * dblRelAcc and dblFAccSol. */
 enum dbl_par_type_Clarabel {
  /// absolute tolerance of the certificates of infeasibility
  dblClarabelInfeasAbsTol = dblLastAlgParMRS ,
  /// relative tolerance of the certificates of infeasibility
  dblClarabelInfeasRelTol ,
  /// first allowed new double parameter for derived classes
  dblLastAlgParClarabel
  };

/** @} ---------------------------------------------------------------------*/
/*------------------- CONSTRUCTING AND DESTRUCTING -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing ClarabelMILPSolver
 * @{ */

 /// void constructor
 ClarabelMILPSolver( void );

/*--------------------------------------------------------------------------*/
 /// destructor

 ~ClarabelMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of MILPSolver that are redefined
 * @{ */

 /// clears the problem, together with the data of Clarabel

 void clear_problem( unsigned int what ) override;

/*--------------------------------------------------------------------------*/
 /// loads the problem from the Block into the sparse data of Clarabel
 /** A ConeConstraint is a cone of Clarabel whose rows of A are - F and whose
  * b is g, after the zero and nonnegative ones; a rotated second-order cone
  * is the second-order one of ( u + v , u - v , sqrt( 2 ) w ), and the rows
  * of an exponential cone are permuted to the order of Clarabel. */

 void load_problem( void ) override;

/*--------------------------------------------------------------------------*/
 /// Clarabel takes the four cones of ConeConstraint, in any valid dimension
 /** The power cone of dimension k > 3 is the generalized power cone of
  * Clarabel with powers ( alpha , 1 - alpha ). */

 [[nodiscard]] bool supports_cone( const ConeConstraint & c ) const override {
  return( c.get_cone_kind() < ConeConstraint::eConeKindLast );
  }

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS FOR READING RESULTS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any)
 * @{ */

 /// returns a lower bound on the optimal objective function value

 OFValue get_lb( void ) override;

 /// returns an upper bound on the optimal objective function value

 OFValue get_ub( void ) override;

 /// returns true if a primal solution is available

 bool has_var_solution( void ) override;

 /// returns the objective function value of the primal solution

 OFValue get_var_value( void ) override;

 /// writes the primal solution in the Variable of the Block

 void get_var_solution( Configuration * solc = nullptr ) override;

 /// returns true if a dual solution is available

 bool has_dual_solution( void ) override;

 /// returns true if the dual solution is feasible

 bool is_dual_feasible( void ) override;

 /// writes the dual solution in the Constraint of the Block

 void get_dual_solution( Configuration * solc = nullptr ) override;

 /// returns true if Clarabel has said that the problem is dual infeasible

 bool has_var_direction( void ) override;

 /// writes the unbounded ray in the Variable of the Block

 void get_var_direction( Configuration * dirc = nullptr ) override;

 /// returns true if Clarabel has said that the problem is primal infeasible

 bool has_dual_direction( void ) override;

 /// writes the Farkas certificate in the Constraint of the Block

 void get_dual_direction( Configuration * dirc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/
 using MILPRelaxationSolver::set_par;  // restore the hidden overloaded methods
 using MILPRelaxationSolver::get_int_par;
 using MILPRelaxationSolver::get_dbl_par;

/** @name Handling the parameters of ClarabelMILPSolver
 *
 * Besides those of MILPSolver and those of Clarabel above, the standard
 * intMaxIter (the iteration limit of Clarabel), intMaxThread (the threads
 * of its factorization, max_threads: 0 all those of the machine, 1 none
 * but the caller, which Clarabel uses only when it is built with the
 * feature faer-sparse, as the installer of MILPSolver does, since its
 * default factorization QDLDL is sequential), intLogVerb (any positive
 * value has Clarabel print its log), dblMaxTime (its time limit, in
 * seconds), dblAbsAcc and dblRelAcc (its absolute and relative tolerances
 * on the duality gap, tol_gap_abs and tol_gap_rel) and dblFAccSol (its
 * relative tolerance on the primal and dual residuals, tol_feas) are
 * handled, their default being those of Clarabel.
 * @{ */

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( MILPRelaxationSolver::get_num_dbl_par()
	  + dblLastAlgParClarabel - dblLastAlgParMRS );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// sets up Clarabel on the loaded problem and solves it

 int guts_of_compute( void ) override;

 /// the problem is loaded again on a Modification that changes more than data

 bool reload_on_modification( void ) override { return( true ); }

 /// the data are changed in place [see update_data()]

 bool updates_in_place( void ) const override { return( true ); }

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE PART --------------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /// translates a status of Clarabel into a return status of compute()

 static int decode_status( int status );

 /// true if the last solve has given a primal solution

 [[nodiscard]] bool solved( void ) const;

 /// writes the problem in the format of Clarabel out of that of MILPSolver

 void make_data( void );

 /// writes the linear term q out of the Objective of MILPSolver

 void make_q( void );

 /// writes the rows of A of each constraint [see d_up], and b
 /** \p meq is the number of rows of the zero cone, which come first. */

 void make_sides( std::vector< int > & up , std::vector< int > & lo ,
                  std::vector< double > & b , int & meq ) const;

 /// gives Clarabel the data changed in place [see MILPSolver::f_changed]
 /** The new q and b are given to the solver of Clarabel already set up if
  * the rows of A are the same; otherwise, or if the sense has changed, the
  * data are made again and Clarabel set up again. */

 void update_data( void );

 /// appends the rows of the enforced ConeConstraint to \p t and #d_cb
 /** \p t are the triplets ( ( column , row ) , value ) of A, the rows of
  * the cones starting at \p row0. */

 void make_cones( std::vector< std::pair< std::pair< int , int > ,
                                          double > > & t , int row0 );

 /// writes the duals of the ConeConstraint out of the multipliers \p z
 /** Writes - \p s M^T z in each enforced ConeConstraint, M being the
  * linear map from its rows to those of Clarabel, and zero in a relaxed
  * one; if \p dj is not nullptr, subtracts F^T M^T z from it. */

 void write_cone_duals( double s , std::vector< double > * dj );

 /// releases the solver of Clarabel

 void free_solver( void );

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 // the problem in the format of Clarabel: P and A are in compressed sparse
 // column format, P only with its upper triangle, and the rows of A are
 // the d_meq ones of the zero cone followed by those of the nonnegative
 // orthant

 using csc_idx = std::uintptr_t;  ///< the type of the indices of Clarabel

 int d_n = 0;                    ///< number of variables
 int d_m = 0;                    ///< number of rows of A
 int d_meq = 0;                  ///< number of rows in the zero cone
 double d_sign = 1;              ///< -1 if a maximization was negated

 std::vector< csc_idx > d_Pbeg;  ///< column starts of P
 std::vector< csc_idx > d_Pind;  ///< row indices of P
 std::vector< double > d_Pval;   ///< values of P
 std::vector< double > d_q;      ///< linear term

 std::vector< csc_idx > d_Abeg;  ///< column starts of A
 std::vector< csc_idx > d_Aind;  ///< row indices of A
 std::vector< double > d_Aval;   ///< values of A
 std::vector< double > d_b;      ///< right-hand side of A x + s = b

 // the rows of A of each constraint: the bounds of the variables first,
 // then the rows of MILPSolver; an equality has its row in d_up, and -1
 // says that there is none

 std::vector< int > d_up;        ///< row of the upper side
 std::vector< int > d_lo;        ///< row of the lower side

 // the ConeConstraint, whose rows of A follow those of the nonnegative
 // orthant

 std::vector< double > d_cb;     ///< b of the rows of the cones
 std::vector< int > d_cslot;     ///< the slot of each cone given
 std::vector< int > d_crow;      ///< the first row of each cone given
 /// the powers of each cone given, which Clarabel points to for a
 /// generalized power cone, and which must then live as long as its solver
 std::vector< std::array< double , 2 > > d_alpha;

 bool d_loaded = false;          ///< true if d_solver is not up to date

 void * d_solver = nullptr;      ///< the solver of Clarabel, if any
 std::array< double , 8 > d_key{};  ///< the settings it has been made with

 std::vector< double > d_x;      ///< primal solution, or unbounded ray
 std::vector< double > d_z;      ///< multipliers of the rows of A, or ray
 double d_fval = 0;              ///< value of the last solution
 int d_status = 0;               ///< the status of Clarabel of the last solve

 // the parameters of Clarabel

 int d_max_iter;                 ///< intMaxIter
 int d_max_threads;              ///< intMaxThread
 double d_max_time = Inf< double >(); ///< dblMaxTime
 double d_tol_gap_abs;           ///< dblAbsAcc
 double d_tol_gap_rel;           ///< dblRelAcc
 double d_tol_feas;              ///< dblFAccSol
 double d_tol_infeas_abs;        ///< dblClarabelInfeasAbsTol
 double d_tol_infeas_rel;        ///< dblClarabelInfeasRelTol

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( ClarabelMILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* ClarabelMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File ClarabelMILPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
