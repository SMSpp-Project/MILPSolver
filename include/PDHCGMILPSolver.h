/*--------------------------------------------------------------------------*/
/*------------------------- File PDHCGMILPSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the PDHCGMILPSolver class, implementing the MILPSolver
 * interface for convex Quadratic Programs with linear and conic constraints
 * using the first-order primal-dual solver PDHCG.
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

#ifndef __PDHCGMILPSOLVER_H
 #define __PDHCGMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <string>
#include <vector>

#include <pdhcg.h>

#include "MILPRelaxationSolver.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS PDHCGMILPSolver ---------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving convex QP Blocks via the solver PDHCG
/** The PDHCGMILPSolver implements the MILPSolver interface using PDHCG, the
 * open-source primal-dual hybrid conjugate gradient solver for convex
 * quadratic conic programs
 *
 * \f[
 *   \min \{ \tfrac{1}{2} x^\top Q x + c^\top x \,:\,
 *           l \leq A x \leq u \,,\, \underline{x} \leq x \leq \overline{x}
 *           \,,\, F x + g \in \mathcal{K} \} \,,
 * \f]
 *
 * a first-order method whose iterations only need products with \f$ Q \f$
 * and \f$ A \f$, run on the CPU (with OpenMP) or on a GPU (with CUDA) as
 * strPDHCGDevice says, where \f$ Q \f$ only needs to be positive
 * semidefinite (a zero \f$ Q \f$, i.e., that of a Linear Program, is given
 * to PDHCG as such). It is registered in the Solver factory, hence it can
 * be selected by name ("PDHCGMILPSolver") in a BlockSolverConfig.
 *
 * The rows of \f$ A \f$ are those of the problem with at least one finite
 * side, the bounds of the variables are those of PDHCG, whose multipliers
 * are the reduced costs, and each ConeConstraint is an affine cone of
 * PDHCG, \f$ \mathcal{K} \f$ being their product [see supports_cone()].
 *
 * PDHCG keeps no solver between two solves: each one gives it the problem
 * as it is, a Modification that changes the linear part of the Objective,
 * the bounds of the variables or the sides of the rows changing the data in
 * place [see MILPSolver::updates_in_place()] and any other one having the
 * problem loaded again whole from the Block [see
 * MILPSolver::reload_on_modification()]. After the first solve, each one
 * starts from the primal and dual solution of the previous one, on the
 * variables, rows and cones that are still there (see intPDHCGWarmStart).
 *
 * The following restrictions apply:
 *
 * - quadratic constraints are not supported, and integer variables are only
 *   accepted if relaxed via intRelaxIntVars;
 *
 * - PDHCG stops on relative tolerances only, dblFAccSol on the primal and
 *   dual residuals and dblRelAcc on the gap, both relative to the norms of
 *   the data; dblAbsAcc is not used;
 *
 * - if intMaxIter or dblMaxTime stop PDHCG before the tolerances are met,
 *   its last iterate is given as an approximate primal and dual solution,
 *   but compute() returns kStopIter or kStopTime and both get_lb() and
 *   get_ub() are infinite, the solution not being certified;
 *
 * - the value of the solution is computed from it rather than taken from
 *   PDHCG, and both get_lb() and get_ub() return it;
 *
 * - PDHCG says when a problem is primal or dual infeasible, which gives
 *   kInfeasible or kUnbounded, but gives no certificate: neither the
 *   unbounded ray nor the Farkas certificate is available;
 *
 * - a problem that PDHCG only says to be infeasible or unbounded ends with
 *   kError.
 *
 * The method of PDHCG is described in Y. Huang, W. Zhang, H. Li, D. Ge,
 * H. Liu, Y. Ye, "A restarted primal-dual hybrid conjugate gradient method
 * for large-scale quadratic programming", INFORMS J. Comput., 2025,
 * doi:10.1287/ijoc.2024.0983, and its extension to the cones in H. Li,
 * Y. Huang, H. Liu, D. Ge, Y. Ye, "GPU-accelerated conic quadratic
 * programming with local linear convergence under strict
 * complementarity", arXiv:2608.09159, 2026. */

class PDHCGMILPSolver : public MILPRelaxationSolver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types of PDHCGMILPSolver
 * @{ */

 /// public enum for the integer algorithmic parameters
 /** Public enum describing the different algorithmic parameters of int type
  * that PDHCGMILPSolver has in addition to those of MILPSolver. The value
  * intLastAlgParPDHCG is provided so that the list can be easily further
  * extended by derived classes. */
 enum int_par_type_PDHCG {
  /// whether a solve starts from the solution of the previous one
  /**< If 1 [default], each solve after the first starts from the primal
   * and dual solution of the previous one, on the variables, rows and cones
   * that are still there [see MILPSolver::previous_column_index()], the new
   * ones at 0; if 0, each solve starts from zero. */
  intPDHCGWarmStart = intLastAlgParMRS ,
  /// number of iterations of the Ruiz scaling in the infinity norm
  intPDHCGRuizIter ,
  /// number of iterations of the Curtis-Reid scaling
  intPDHCGCurtisReidIter ,
  /// whether the objective and the bounds are rescaled (default 1)
  intPDHCGBoundObjRescaling ,
  /// whether the scaling keeps the cones (default 1)
  intPDHCGConePreserving ,
  /// whether the diagonal Jacobi preconditioner is used (default 1)
  intPDHCGDiagPrecond ,
  /// number of iterations between two checks of termination
  intPDHCGEvalFreq ,
  /// the norm of the residuals of the termination: 0 two, 1 infinity
  intPDHCGOptNorm ,
  /// the step with a non-diagonal Q: 0 inner solve, 1 linearized
  intPDHCGNonDiagQuadMode ,
  /// iteration limit of the inner solver of the step with non-diagonal Q
  intPDHCGInnerIterLimit ,
  /// iteration limit of the power method on the norm of A
  intPDHCGSVMaxIter ,
  /// first allowed new int parameter for derived classes
  intLastAlgParPDHCG
  };

 /// public enum for the double algorithmic parameters
 /** Public enum describing the different algorithmic parameters of double
  * type that PDHCGMILPSolver has in addition to those of MILPSolver. The
  * value dblLastAlgParPDHCG is provided so that the list can be easily
  * further extended by derived classes. Note that the relative tolerance on
  * the primal and dual residuals (eps_feasible_relative of PDHCG) is the
  * standard dblFAccSol, and that on the gap (eps_optimal_relative) the
  * standard dblRelAcc. */
 enum dbl_par_type_PDHCG {
  /// tolerance of the certificates of infeasibility (eps_infeasible)
  dblPDHCGEpsInfeas = dblLastAlgParMRS ,
  /// the alpha of the step sizes of Pock and Chambolle, < 0 for none
  dblPDHCGPockChambolleAlpha ,
  /// the coefficient of the reflection, in ( 0 , 2 )
  dblPDHCGReflection ,
  /// initial tolerance of the inner solver of the step with non-diagonal Q
  dblPDHCGInnerInitTol ,
  /// final tolerance of the inner solver of the step with non-diagonal Q
  dblPDHCGInnerMinTol ,
  /// tolerance of the power method on the norm of A
  dblPDHCGSVTol ,
  /// the threshold of the artificial restarts
  dblPDHCGArtificialRestart ,
  /// the sufficient reduction of the error for a restart
  dblPDHCGSufficientRestart ,
  /// the necessary reduction of the error for a restart
  dblPDHCGNecessaryRestart ,
  /// first allowed new double parameter for derived classes
  dblLastAlgParPDHCG
  };

 /// public enum for the string algorithmic parameters
 /** Public enum describing the different algorithmic parameters of string
  * type that PDHCGMILPSolver has in addition to those of
  * MILPRelaxationSolver. The value strLastAlgParPDHCG is provided so that
  * the list can be easily further extended by derived classes. */
 enum str_par_type_PDHCG {
  /// the device that PDHCG runs on
  /**< "cpu", "cuda" or "auto" [default], the last being the default of the
   * build of PDHCG (CUDA before CPU, if both are there); only a device
   * that PDHCG has been built with can be chosen, and PDHCG does not fall
   * back to the CPU if CUDA does not start. */
  strPDHCGDevice = strLastAlgParMRS ,
  /// first allowed new string parameter for derived classes
  strLastAlgParPDHCG
  };

/** @} ---------------------------------------------------------------------*/
/*------------------- CONSTRUCTING AND DESTRUCTING -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing PDHCGMILPSolver
 * @{ */

 /// void constructor
 PDHCGMILPSolver( void );

/*--------------------------------------------------------------------------*/
 /// destructor: releases the problem of PDHCG

 ~PDHCGMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of MILPSolver that are redefined
 * @{ */

 /// clears the problem, together with that of PDHCG

 void clear_problem( unsigned int what ) override;

/*--------------------------------------------------------------------------*/
 /// loads the problem from the Block into the data of PDHCG
 /** A ConeConstraint is an affine cone of PDHCG, whose rows of F x + g are
  * permuted to the order of PDHCG: the head of a second-order cone and the
  * two first rows of a rotated one go last, a second-order cone of
  * dimension 1 getting a zero row before its head, and the rows of an
  * exponential cone are reversed. */

 void load_problem( void ) override;

/*--------------------------------------------------------------------------*/
 /// PDHCG takes the second-order cones, the exponential one and the power
 /// one if k = 3
 /** The power cone of PDHCG has dimension 3, hence a PowerConeConstraint
  * of dimension k > 3 is refused. */

 [[nodiscard]] bool supports_cone( const ConeConstraint & c ) const override;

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

 /// PDHCG gives no certificate of dual infeasibility

 bool has_var_direction( void ) override { return( false ); }

 /// PDHCG gives no certificate of primal infeasibility

 bool has_dual_direction( void ) override { return( false ); }

/** @} ---------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/
 using MILPRelaxationSolver::set_par;  // restore the hidden overloaded methods
 using MILPRelaxationSolver::get_int_par;
 using MILPRelaxationSolver::get_dbl_par;

/** @name Handling the parameters of PDHCGMILPSolver
 *
 * Besides those of MILPSolver and those of PDHCG above, the standard
 * intMaxIter (the iteration limit of PDHCG), intMaxThread (the number of
 * OpenMP threads on the CPU, 0 for the default of OpenMP, ignored on the
 * GPU), dblMaxTime (its time limit), dblFAccSol (its relative tolerance on
 * the primal and dual residuals), dblRelAcc (its relative tolerance on the
 * gap) and intLogVerb (its log on stdout if positive) are handled.
 * @{ */

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( MILPRelaxationSolver::get_num_int_par()
	  + intLastAlgParPDHCG - intLastAlgParMRS );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( MILPRelaxationSolver::get_num_dbl_par()
	  + dblLastAlgParPDHCG - dblLastAlgParMRS );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( MILPRelaxationSolver::get_num_str_par()
	  + strLastAlgParPDHCG - strLastAlgParMRS );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// gives PDHCG the problem, if it has changed, and solves it

 int guts_of_compute( void ) override;

 /// the problem is loaded again on a Modification that changes more than data

 bool reload_on_modification( void ) override { return( true ); }

 /// the data are changed in place [see update_data()]

 bool updates_in_place( void ) const override { return( true ); }

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE PART --------------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /// translates the status of the last solve into that of compute()

 [[nodiscard]] int decode_status( void ) const;

 /// releases the problem of PDHCG

 void free_problem( void );

 /// writes the problem in the format of PDHCG out of that of MILPSolver

 void make_data( void );

 /// writes the linear term c out of the Objective of MILPSolver

 void make_c( void );

 /// writes the sides of the rows of A and the bounds of the variables
 /** \p row_pos gets the position of each row of the problem in A, -1 for
  * one with no finite side, which is left out. */

 void make_sides( std::vector< int > & row_pos ,
                  std::vector< double > & cl , std::vector< double > & cu ,
                  std::vector< double > & xl ,
                  std::vector< double > & xu ) const;

 /// writes F, g and the cone specifications of the enforced ConeConstraint

 void make_cones( void );

 /// writes the duals of the ConeConstraint out of the multipliers of PDHCG
 /** Writes - \p s a in each enforced ConeConstraint, a being the
  * multiplier of PDHCG of its rows permuted back to their order, and empties
  * the dual of the relaxed ones. */

 void write_cone_duals( double s );

 /// gives PDHCG the data changed in place [see MILPSolver::f_changed]

 void update_data( void );

 /// true if the last solve has given an optimal solution

 [[nodiscard]] bool solved( void ) const;

 /// true if the last solve has given a solution, possibly approximate

 [[nodiscard]] bool has_solution( void ) const;

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 // the problem in the format of PDHCG: Q (whole, not a triangle), A and F
 // in compressed sparse rows, with cl <= A x <= cu, xl <= x <= xu and the
 // rows of F x + g in the cones

 int d_n = 0;                    ///< number of variables
 int d_m = 0;                    ///< number of rows of A
 int d_p = 0;                    ///< number of rows of F
 double d_sign = 1;              ///< -1 if a maximization was negated

 std::vector< int > d_Qp;        ///< row starts of Q
 std::vector< int > d_Qi;        ///< column indices of Q
 std::vector< double > d_Qx;     ///< values of Q
 std::vector< double > d_c;      ///< linear term
 std::vector< int > d_Ap;        ///< row starts of A
 std::vector< int > d_Ai;        ///< column indices of A
 std::vector< double > d_Ax;     ///< values of A
 std::vector< double > d_cl;     ///< lower sides of the rows of A
 std::vector< double > d_cu;     ///< upper sides of the rows of A
 std::vector< double > d_xl;     ///< lower bounds of the variables
 std::vector< double > d_xu;     ///< upper bounds of the variables

 /// position of each row of the problem in A, or -1 if it is left out
 std::vector< int > d_row_pos;

 std::vector< int > d_Fp;        ///< row starts of F
 std::vector< int > d_Fi;        ///< column indices of F
 std::vector< double > d_Fx;     ///< values of F
 std::vector< double > d_g;      ///< offset of the rows of F
 std::vector< cone_spec_t > d_cones;  ///< the cones of PDHCG
 std::vector< int > d_cslot;     ///< the slot of each cone given
 /// the row of its ConeConstraint that each row of F is, -1 for none
 std::vector< int > d_csrc;

 qp_problem_t * d_prob = nullptr;  ///< the problem of PDHCG, if any
 bool d_changed = true;          ///< true if d_prob is not the problem
 bool d_reloading = false;       ///< true within load_problem()

 std::vector< double > d_x;      ///< primal solution
 std::vector< double > d_y;      ///< multipliers of the rows of A and F
 std::vector< double > d_rc;     ///< reduced costs
 double d_fval = 0;              ///< value of the last solution
 int d_status = -1;              ///< status of the last solve

 pdhg_parameters_t d_params;          ///< the parameters of PDHCG
 double d_max_time = Inf< double >(); ///< dblMaxTime
 std::string d_device;                ///< strPDHCGDevice
 bool d_warm_start = true;            ///< intPDHCGWarmStart

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( PDHCGMILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* PDHCGMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File PDHCGMILPSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
