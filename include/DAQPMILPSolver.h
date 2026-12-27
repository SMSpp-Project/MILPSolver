/*--------------------------------------------------------------------------*/
/*-------------------------- File DAQPMILPSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the DAQPMILPSolver class, implementing the MILPSolver
 * interface for convex Quadratic Programs with linear constraints using the
 * dual active-set solver DAQP.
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

#ifndef __DAQPMILPSOLVER_H
 #define __DAQPMILPSOLVER_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <string>
#include <vector>

#include "MILPRelaxationSolver.h"

#include <daqp/api.h>

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS DAQPMILPSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// class for solving convex QP Blocks via the dual active-set solver DAQP
/** The DAQPMILPSolver implements the MILPSolver interface using DAQP, an
 * open-source dual active-set solver for convex Quadratic Programs
 *
 * \f[
 *   \min \{ \tfrac{1}{2} x^\top H x + f^\top x \,:\,
 *           l \leq x \leq u \,,\, b_l \leq A x \leq b_u \} \,,
 * \f]
 *
 * where \f$ H \f$ is dense and only needs to be positive semidefinite (a
 * singular or zero \f$ H \f$, e.g., that of a Linear Program, is dealt with
 * by the proximal-point iterations of DAQP). It is registered in the Solver
 * factory, hence it can be selected by name ("DAQPMILPSolver") in a
 * BlockSolverConfig.
 *
 * The data are kept dense: DAQP is meant for the small and medium problems,
 * typically solved many times with small changes, where an active-set
 * method is at its best, since the working set of the previous solution is
 * a good start for the next one (see intDAQPWarmStart); the iterations of
 * DAQP in the last compute() are given by get_elapsed_iterations(). DAQP
 * is given the problem without its fixed columns and its free rows [see
 * MILPSolver::DenseQP].
 *
 * The following restrictions apply:
 *
 * - quadratic constraints are not supported, and integer variables are only
 *   accepted if relaxed via intRelaxIntVars;
 *
 * - DAQP does not support changing the structure of the loaded problem: a
 *   Modification that changes the linear part of the Objective, the bounds
 *   of the variables or the sides of the rows is given to the workspace
 *   already set up, which keeps its factorization and its working set, as
 *   long as the columns and the rows that DAQP is given and the
 *   constraints that the problem fixes are the same [see
 *   MILPSolver::updates_in_place()], and as a new problem (below)
 *   otherwise; any other one has the problem loaded again whole from the
 *   Block [see MILPSolver::reload_on_modification()], and the working set
 *   of the previous solution, on the variables and rows that are still
 *   there, is the start of the next one, but for the constraints that
 *   either problem fixes (a variable with equal bounds, an equality row),
 *   which are active in the new one if and only if it fixes them;
 *
 * - a new problem (loaded again, or whose rows have changed in place) with
 *   the same columns and the same H as the one DAQP is set up on is given
 *   to the workspace already set up, rather than set up again, if
 *   intDAQPWarmStart is 1: its rows are those of the old one that are
 *   still there, in the same order, followed by the new ones [see
 *   MILPSolver::previous_row_index()]. If the working set of the last solve
 *   is still made of the same constraints, with the same coefficients and
 *   fixed by the problem if and only if they were before, its
 *   factorization is kept, i.e., rows are added (e.g., the cuts of a
 *   separation), and rows out of it removed or changed, transforming only
 *   the new and the changed rows \f$ a_i \f$ into the rows
 *   \f$ m_i = R^{-\top} a_i / \| R^{-\top} a_i \| \f$ of the dual of DAQP,
 *   with \f$ H = R^\top R \f$; otherwise (e.g., the coefficients of an
 *   equality row change) the working set is factorized again out of the
 *   constraints that the problem fixes and of those of the last working set
 *   still there, the factor R being kept. Either way the solve starts from
 *   the working set that a new setup would start from; the counts of the
 *   setups, of the two kinds of reuse and of the changes in place are
 *   given by get_setup_counts(), and logged after each solve if intLogVerb
 *   is at least 1. A workspace with parts that the reuse does not carry
 *   over, in the versions of DAQP that have them (weights of soft
 *   constraints, an implicit M, the data of a branch and bound or of an
 *   AVI), is set up from scratch, and counted apart;
 *
 * - a problem whose H is singular, e.g., a Linear Program, is solved by
 *   proximal-point iterations, whose solution and multipliers are accurate
 *   to about the regularization (see dblDAQPEpsProx), e.g., a multiplier
 *   of 1 may come out as 0.999999; the value of the solution is computed
 *   from it rather than taken from DAQP;
 *
 * - DAQP does not detect that a problem whose H is singular is unbounded
 *   below, its proximal-point iterations then running to the iteration
 *   limit: a solve that ends there, or cycling, is unbounded (kUnbounded)
 *   if the problem has a feasible point and a direction of recession d
 *   with H d = 0 along which the objective decreases, which is looked for
 *   in the kernel of H as the projection of the opposite of the linear
 *   term on the cone of the finite bounds and sides, and checked on the
 *   problem [see descent_ray()]; it keeps its status otherwise;
 *
 * - no unbounded ray or infeasibility certificate is provided, i.e., the
 *   has_var_direction() / has_dual_direction() interface of CDASolver is
 *   not implemented.
 *
 * The method of DAQP is described in D. Arnström, A. Bemporad, D. Axehill,
 * "A dual active-set solver for embedded quadratic programming using
 * recursive LDL^T updates", IEEE Trans. Automat. Control 67(8), 2022,
 * 4362-4369, doi:10.1109/TAC.2022.3176430. */

class DAQPMILPSolver : public MILPRelaxationSolver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types of DAQPMILPSolver
 * @{ */

 /// public enum for the integer algorithmic parameters
 /** Public enum describing the different algorithmic parameters of int type
  * that DAQPMILPSolver has in addition to those of MILPSolver. The value
  * intLastAlgParDAQP is provided so that the list can be easily further
  * extended by derived classes. */
 enum int_par_type_DAQP {
  /// whether a solve starts from the working set of the previous one
  /**< If 1 [default], each solve after the first starts from the working
   * set, i.e., the set of the constraints active at the solution, of the
   * previous one, on the variables and rows that are still there [see
   * MILPSolver::previous_column_index()], the new ones inactive; if 0,
   * each solve starts from the empty working set. */
  intDAQPWarmStart = intLastAlgParMRS ,
  /// how the equality constraints are eliminated before the solve
  /**< The value of eq_reduction in DAQPSettings: -1 never, 0 [default]
   * only in a solve from scratch, 1 also in a warm-started one; ignored by
   * the versions of DAQP (up to 0.9) that have no elimination. */
  intDAQPEqReduction ,
  /// number of non-improving iterations after which DAQP declares cycling
  /**< The value of cycle_tol in DAQPSettings: a solve that DAQP ends as
   * cycling is repeated from scratch with 10 and then 100 times as many
   * (at least 10 and 100), and the value is restored after. */
  intDAQPCycleTol ,
  /// first allowed new int parameter for derived classes
  intLastAlgParDAQP
  };

 /// public enum for the double algorithmic parameters
 /** Public enum describing the different algorithmic parameters of double
  * type that DAQPMILPSolver has in addition to those of MILPSolver. The
  * value dblLastAlgParDAQP is provided so that the list can be easily
  * further extended by derived classes. Note that the tolerance on the
  * primal feasibility is the standard dblFAccSol. */
 enum dbl_par_type_DAQP {
  /// tolerance on the dual feasibility, i.e., on the sign of multipliers
  dblDAQPDualTol = dblLastAlgParMRS ,
  /// value below which a number is taken as zero
  dblDAQPZeroTol ,
  /// tolerance on the pivots of the updates of the factorization
  dblDAQPPivotTol ,
  /// regularization of the proximal-point iterations for a singular H
  /**< The value of eps_prox in DAQPSettings: if negative [default], the
   * proximal-point iterations are used, with regularization equal to the
   * absolute value, only if H is found to be singular; if positive, they
   * are always used; if 0, never. */
  dblDAQPEpsProx ,
  /// tolerance of the proximal-point iterations (< 0 for automatic)
  dblDAQPEtaProx ,
  /// first allowed new double parameter for derived classes
  dblLastAlgParDAQP
  };

 /// how many times the workspace of DAQP has been set up or reused
 /** The counts since the construction of the DAQPMILPSolver [see
  * get_setup_counts()]. */
 struct SetupCounts {
  long setups = 0;    ///< workspaces set up from scratch
  long kept = 0;      ///< new problems given, factorization kept
  long refactor = 0;  ///< new problems given, working set factorized again
  long updates = 0;   ///< objective, bounds or sides changed in place
  long unsupported = 0;  ///< new problems set up from scratch although
                         ///< reusable, the workspace having parts the
                         ///< reuse does not carry over
  };

/** @} ---------------------------------------------------------------------*/
/*------------------- CONSTRUCTING AND DESTRUCTING -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing DAQPMILPSolver
 * @{ */

 /// void constructor
 DAQPMILPSolver( void );

/*--------------------------------------------------------------------------*/
 /// destructor: releases the DAQP workspace

 ~DAQPMILPSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of MILPSolver that are redefined
 * @{ */

 /// clears the problem, together with the DAQP workspace

 void clear_problem( unsigned int what ) override;

/*--------------------------------------------------------------------------*/
 /// loads the problem from the Block into the dense data of DAQP

 void load_problem( void ) override;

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

 /// the primal solution of the last compute(), by column [see
 /// MILPSolver::get_col_solution()]
 void get_col_solution( std::vector< double > & x ) override;

 /// the working set of the last solve
 /** A MILPSolverState whose statuses are the senses of DAQP (active, at
  * the upper side) of the columns and then of the rows of MILPSolver, in
  * col_stat, with row_stat empty; nullptr if no solve has been done. */

 [[nodiscard]] State * get_State( void ) const override;

 /// the working set the next solve starts from
 /** A MILPSolverState of a DAQPMILPSolver of the same columns and rows,
  * which the next solve starts from as from the working set of a previous
  * solve; DAQP is then set up again, i.e., its factorization is made from
  * scratch. Any other State is ignored. */

 void put_State( const State & state ) override;

 /// as put_State( const State & ), moving the statuses
 void put_State( State && state ) override;

 /// returns true if a dual solution is available

 bool has_dual_solution( void ) override;

 /// returns true if the dual solution is feasible

 bool is_dual_feasible( void ) override;

 /// writes the dual solution in the Constraint of the Block

 void get_dual_solution( Configuration * solc = nullptr ) override;

 /// how many times the workspace of DAQP has been set up or reused
 /** A new problem is either set up from scratch, or given to the workspace
  * already set up, keeping the factorization of the working set or
  * factorizing it again [see the general notes]; a change of the linear
  * term, of the bounds or of the sides alone is an update in place. */

 [[nodiscard]] const SetupCounts & get_setup_counts( void ) const {
  return( d_counts );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/
 using MILPRelaxationSolver::set_par;  // restore the hidden overloaded methods
 using MILPRelaxationSolver::get_int_par;
 using MILPRelaxationSolver::get_dbl_par;

/** @name Handling the parameters of DAQPMILPSolver
 *
 * Besides those of MILPSolver and those of DAQP above, the standard
 * intMaxIter (the iteration limit of DAQP), dblMaxTime (its time limit, in
 * seconds), dblFAccSol (its tolerance on the primal feasibility) and
 * intLogVerb (if at least 1, a line after each solve with its status, its
 * iterations and how many times, since the solve before, the workspace has
 * been set up, reused or updated [see get_setup_counts()]) are handled.
 * @{ */

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( MILPRelaxationSolver::get_num_int_par()
	  + intLastAlgParDAQP - intLastAlgParMRS );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( MILPRelaxationSolver::get_num_dbl_par()
	  + dblLastAlgParDAQP - dblLastAlgParMRS );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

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

 /// sets up DAQP on the loaded problem, if needed, and solves it

 int guts_of_compute( void ) override;

 /// the problem is loaded again on a Modification that changes more than data

 bool reload_on_modification( void ) override { return( true ); }

 /// the data are changed in place [see update_data()]

 bool updates_in_place( void ) const override { return( true ); }

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE PART --------------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /// translates an exit flag of DAQP into a return status of compute()

 static int decode_exitflag( int exitflag );

 /// frees the DAQP workspace, keeping its working set for the next start

 void free_workspace( void );

 /// makes d_dq the problem DAQP is to be set up on
 /** Writes the sizes, the sides and the vectors of the solution out of
  * d_dq, the problem in the format of DAQP made by make_dense_qp() (the
  * fixed columns and the free rows are not given to DAQP), so that the
  * next solve sets DAQP up. */

 void use_data( void );

 /// writes the sides d_bl, d_bu and d_fixed out of d_dq

 void make_sides( void );

 /// gives DAQP the data changed in place [see MILPSolver::f_changed]
 /** The new linear term and sides are written over the old ones and given
  * to the workspace already set up [see MILPSolver::refresh_dense_qp()];
  * if the columns or the rows of the problem change it is made again and
  * given to the workspace if it can be [see reuse_workspace()], and DAQP
  * is set up again if the constraints that it fixes change. */

 void update_data( void );

 /// gives the workspace already set up the new problem \p qp
 /** If \p qp has the same columns, H and sign as d_dq, its rows are put
  * in the order of the general notes (those of d_dq that are still there,
  * then the new ones), \p qp becomes d_dq and the workspace is given it,
  * keeping the factorization of the working set or factorizing it again;
  * returns false, with \p qp possibly reordered and the workspace
  * untouched, if this cannot be done (nor is it if intDAQPWarmStart is 0).
  * The rows of d_dq are found in \p qp by their index in MILPSolver,
  * passed through previous_row_index() (and the columns through
  * previous_column_index()) if \p reloaded is true. */

 bool reuse_workspace( DenseQP & qp , bool reloaded );

 /// puts the rows of \p qp in the order \p order
 /** Row t of \p qp becomes the row order[ t ] of the old one. */

 static void permute_rows( DenseQP & qp , const std::vector< int > & order );

 /// true if the rows and the bounds of the problem admit a point
 /** Solves the problem with no linear term, which has a solution if and
  * only if the rows and the bounds are feasible, H being positive
  * semidefinite, on a workspace of its own. */

 bool rows_feasible( void );

 /// true if the problem has a direction of recession of descent
 /** Looks for a direction d with H d = 0 (up to 1e-9 times the largest
  * eigenvalue of H), f' d < 0 and d in the cone of the finite bounds and
  * sides (d_j >= 0 for a finite lower bound, A_i d <= 0 for a finite upper
  * side, and so on): the projection of - f on that cone within the kernel
  * of H, a strictly convex QP solved by DAQP, is such a direction if it is
  * not 0. The direction is then checked on the problem, up to the
  * primal_tol of DAQP. Along it, from a feasible point, the objective of
  * the problem decreases without bound. */

 bool descent_ray( void );

 /// true if the last solve has given a primal solution

 [[nodiscard]] bool solved( void ) const;

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 // the problem in the format of DAQP, kept as long as the workspace is,
 // which points to it

 int d_n = 0;                    ///< number of variables
 int d_m = 0;                    ///< number of constraints, bounds included
 double d_sign = 1;              ///< -1 if a maximization was negated

 DenseQP d_dq;                   ///< the problem [see make_dense_qp()]
 std::vector< double > d_bu;     ///< upper sides: bounds, then rows
 std::vector< double > d_bl;     ///< lower sides: bounds, then rows
 std::vector< int > d_sense;     ///< sense of each constraint
 std::vector< int > d_fixed;     ///< sense the problem fixes (equalities)

 DAQPProblem d_qp{};             ///< the problem DAQP is given
 DAQPSettings d_settings{};      ///< the settings DAQP is given
 DAQPWorkspace d_work{};         ///< the workspace of DAQP
 bool d_has_work = false;        ///< true if d_work is set up
 bool d_loaded = false;          ///< true if the problem has changed
 bool d_keep_work = false;       ///< true while load_problem() reads
 SetupCounts d_counts;           ///< [see get_setup_counts()]
 SetupCounts d_logged;           ///< d_counts at the last line of the log

 std::vector< int > d_ws;        ///< working set of the previous solve
 int d_ws_n = -1;                ///< number of columns when d_ws was taken

 std::vector< double > d_x;      ///< primal solution
 std::vector< double > d_lam;    ///< multipliers, bounds then rows
 DAQPResult d_res{};             ///< the result of the last solve
 double d_fval = 0;              ///< value of the last solution
 int d_exitflag = 0;             ///< the exit flag of the last solve

 bool d_warm_start = true;       ///< intDAQPWarmStart
 int d_max_iter = Inf< int >();       ///< intMaxIter
 double d_max_time = Inf< double >(); ///< dblMaxTime

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( DAQPMILPSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* DAQPMILPSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File DAQPMILPSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
