/*--------------------------------------------------------------------------*/
/*--------------------- File FASTQPARelaxationSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the FASTQPARelaxationSolver class, a RelaxationSolver
 * [see ChangeSolver.h] that gives a branch-and-bound driver such as
 * BranchAndXSolver the nodes of the tree of FASTQPAMILPSolver: the bound of
 * a node is that of the dual of a continuous relaxation, solved by FAST-QPA,
 * and its children fix the integer variables in the order of
 * FASTQPAMILPSolver, by intervals of values; and for the State of the
 * warm start that it gives to the driver, the class
 * FASTQPARelaxationSolverState.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli, Antonio Frangioni
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __FASTQPARELAXATIONSOLVER_H
 #define __FASTQPARELAXATIONSOLVER_H
/* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "ChangeSolver.h"

#include "GlobalInformation.h"

#include "FASTQPAMILPSolver.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------- CLASS FASTQPARelaxationSolverState -------------------*/
/*--------------------------------------------------------------------------*/
/// the multipliers and the active sets of a node of FASTQPARelaxationSolver
/** The State of a FASTQPARelaxationSolver after the evaluation of a node:
 * the depth \f$ d \f$ of the node (the number of integer variables fixed
 * there), the multipliers and the active-set estimate of the dual of the
 * relaxation of depth \f$ d \f$ and, if the node is an interval of the
 * \f$ d \f$-th variable, those of the point of the interval that it has
 * evaluated. They are the start of the duals of its children [see
 * FASTQPARelaxationSolver::put_State()]; the data that define a node are
 * never in it, being recomputed exactly along the path. */

class FASTQPARelaxationSolverState : public State
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING THE STATE ---------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: an empty State, to be filled or deserialize()-d
 FASTQPARelaxationSolverState( void ) : State() {}

 /// destructor: does nothing
 ~FASTQPARelaxationSolverState() override = default;

/*--------------------------------------------------------------------------*/
/*-------- METHODS DESCRIBING THE BEHAVIOR OF THE STATE --------------------*/
/*--------------------------------------------------------------------------*/

 /// read the State from the given netCDF::NcGroup
 /** The format is that of serialize(). */

 void deserialize( const netCDF::NcGroup & group ) override;

 /// write the State into the given netCDF::NcGroup
 /** Besides what State::serialize() writes, the group has the attribute
  * "FQRS_Depth" with the depth, the dimensions "FQRS_NumSlots" (1 or 2)
  * and "FQRS_NumRows" (the number m of rows of the dual), and the
  * variables "FQRS_Lam", of type netCDF::NcDouble, and "FQRS_Act", of type
  * netCDF::NcByte, both indexed over FQRS_NumSlots and FQRS_NumRows (in
  * this order), with the multipliers and the active-set estimate of the
  * depth and, in the second slot if there is one, of its evaluated point.
  */

 void serialize( netCDF::NcGroup & group ) const override;

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 int depth = -1;  ///< the depth of the node, -1 if none

 /// the multipliers of the depth and, if any, of the evaluated point
 std::vector< std::vector< double > > lam;

 /// the active-set estimates, one per slot of lam
 std::vector< std::vector< char > > act;

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 /// print a short description of the State
 void print( std::ostream & output ) const override {
  output << "FASTQPARelaxationSolverState [" << this << "] at depth "
	 << depth << " with " << lam.size() << " slots";
  }

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( FASTQPARelaxationSolverState ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS FASTQPARelaxationSolver ----------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the nodes of FASTQPAMILPSolver as a RelaxationSolver
/** The FASTQPARelaxationSolver is a FASTQPAMILPSolver [see
 * FASTQPAMILPSolver.h] that, rather than exploring a tree of its own, gives
 * the bound and the children of one node at a time to a branch-and-bound
 * driver such as BranchAndXSolver, of which it is a RelaxationSolver [see
 * ChangeSolver.h], whose methods of MILPRelaxationSolver it redefines with
 * those of the search of FASTQPAMILPSolver; it is registered in the Solver
 * factory, hence it can be named ("FASTQPARelaxationSolver") in the
 * BlockSolverConfig of the inner Solver of the driver. The problem, its
 * restrictions, the shift of a singular Hessian, the data of every depth and
 * the parameters are those of FASTQPAMILPSolver, and so is the order in
 * which the integer variables \f$ x_0 , \ldots , x_{n_1 - 1} \f$ are
 * fixed.
 *
 * A node is at depth \f$ d \f$, i.e., \f$ x_0 , \ldots , x_{d-1} \f$ are
 * fixed, and it is either the root, where \f$ x_d \f$ is free, or a SIDE,
 * i.e., an interval \f$ [ a , b ] \f$ of integer values of \f$ x_d \f$ (an
 * end possibly infinite) that lies on one side of the value \f$ v_d \f$ of
 * \f$ x_d \f$ in the relaxation of the node that has generated it: below
 * \f$ v_d \f$ if it comes from a change of the upper bound, above if it
 * comes from a change of the lower bound. compute() evaluates the root as
 * FASTQPAMILPSolver evaluates its root, and a side at its point \f$ r \f$
 * closest to \f$ v_d \f$, i.e., \f$ r = b \f$ for a side below and
 * \f$ r = a \f$ for a side above, as FASTQPAMILPSolver evaluates its child
 * fixing \f$ x_d = r \f$. Since the value of the shifted relaxation is
 * convex in the value of \f$ x_d \f$ and minimum at \f$ v_d \f$, the bound
 * \f$ \underline{\ell}_u \f$ of the point \f$ r \f$ with the constant of
 * the shift of \f$ x_d \f$ in bounds the whole side, while the bound
 * \f$ \underline{\ell} \f$ without it bounds the point alone [see the
 * comment of FASTQPAMILPSolver]: the bound of the side is
 * \f$ \min \{ \underline{\ell} , \underline{\ell}_u \} \f$, or
 * \f$ \underline{\ell} \f$ if the side is the point alone. Then branch()
 * returns, in this order,
 *
 * - the near side of \f$ x_{d+1} \f$, i.e., the GroupChange of the fixing
 *   \f$ x_d = r \f$ (AbstractChange::eFixX) and of the bound of
 *   \f$ x_{d+1} \f$ (AbstractChange::eChgUB at \f$ \lfloor v_{d+1}
 *   \rfloor \f$ or AbstractChange::eChgLB at \f$ \lfloor v_{d+1} \rfloor +
 *   1 \f$, within the bounds of the variable, by the rule of
 *   FASTQPAMILPSolver), \f$ v_{d+1} \f$ coming from the dual of the point
 *   \f$ r \f$;
 *
 * - the far side of \f$ x_{d+1} \f$, as above;
 *
 * - the TAIL of the side, \f$ [ a , r - 1 ] \f$ for a side below (the
 *   AbstractChange::eChgUB of \f$ x_d \f$ at \f$ r - 1 \f$), \f$ [ r + 1 ,
 *   b ] \f$ for a side above, if not empty;
 *
 * while the root returns the two sides of \f$ x_0 \f$, the near one first;
 * a side whose point is a leaf, i.e., \f$ d + 1 = n_1 \f$, has no side of
 * \f$ x_{d+1} \f$, and in their place the fixing \f$ x_d = r \f$ alone if
 * the point is a leaf that has not been solved [see eval_node()], which is
 * then evaluated as a root of depth \f$ n_1 \f$ and, if it is not solved
 * again, returns kLowPrecision. Hence each node evaluates one node of
 * FASTQPAMILPSolver, and the two trees can be compared node by node; the
 * order is the one difference, since FASTQPAMILPSolver alternates between
 * the two sides by the distance from \f$ v_d \f$, while the driver explores
 * the near subtree, the far one and the tail in the order it is given them
 * (with BranchAndXSolver, the lazy protocol and depth-first exploration are
 * the closest to FASTQPAMILPSolver).
 *
 * The children that depend on the incumbent are left out of branch() only
 * when the GlobalInformation says that local tightenings are sound [see
 * GlobalInformation::str_LocalFixingAllowed]: those of the point \f$ r \f$
 * when its bound reaches the incumbent, and the tail when
 * \f$ \underline{\ell}_u \f$ does, or when the point is a leaf that has
 * become the incumbent and \f$ x_d \f$ is not shifted, which is what closes
 * a side in FASTQPAMILPSolver; otherwise they are returned, and their
 * bounds fence them. A point whose relaxation is empty empties the whole
 * side, by convexity, and the node is then infeasible whatever the flag. An
 * integer variable with an infinite bound has sides with an infinite end,
 * and since a side yields one tail at a time the tree is finite whenever
 * that of FASTQPAMILPSolver is.
 *
 * The Changes are applied by apply() to the state of the solver and never
 * to the Block, which needs no BoxConstraint on the integer variables; a
 * GroupChange is applied by its parts, and any other Change is applied to
 * the Block. The undo of a bound carries, after the old bound, whether the
 * variable was a side and of which kind, so that applying it brings the
 * solver back exactly. The order of FASTQPAMILPSolver is a contract: a
 * fixing (or a change of bound) of an integer variable other than the next
 * one in the order (the current one), an unfixing other than of the last
 * one fixed, and a change of the bounds of a continuous variable make
 * apply() throw std::invalid_argument (compute(), if the order is not known
 * yet when apply() is called); the BlockSolverConfig of the driver is
 * therefore expected to have this RelaxationSolver alone, or as the one
 * that branches.
 *
 * The state of the path is kept one entry per depth, as in the search of
 * FASTQPAMILPSolver [see FQPath], and recomputed along the fixings of the
 * node, in O(n + m) each, from the deepest entry that is still valid: the
 * dual of a child starts from the multipliers and the active set of its
 * father in a depth-first exploration with no help from the driver, while
 * when the exploration jumps the State of the father [see get_State()]
 * gives them back [see BranchAndXSolver::intNodeState]; any start is valid,
 * the multipliers being dual feasible, so that a missing State only costs
 * time. The cutoff that the driver gives before each evaluation
 * (dblUpCutOff for a minimization, dblLwCutOff for a maximization) is the
 * incumbent of the evaluation, by which the dual of the node is stopped as
 * soon as its bound reaches it [see intFQEarlyPrune].
 *
 * The data of every depth are those of FASTQPAMILPSolver [see FQDepthData];
 * when a GlobalInformation is given [see set_global_information()], they
 * are shared, read-only, by all the FASTQPARelaxationSolver on the same
 * problem (e.g., those of the workers of a parallel exploration), in the
 * Collection< std::shared_ptr< const FQDepthData > > of name
 * str_FQDepthData, under a key computed from what they depend on: the
 * first solver that needs them builds and inserts them, the others take
 * them. Since a Collection has no insertion that fails when the key is
 * there, a solver that has built them inserts them under write_with() if
 * the key is there and with write() otherwise, so that two solvers that
 * build them at once may both insert them, the second replacing the first
 * with equal data; the build at the root, before the parallel exploration
 * starts, makes this rare. The entries are never removed, as the rule of
 * the GlobalInformation is: a change of \f$ Q \f$ or of A adds one.
 *
 * compute() returns kOK with the bound of the node in get_lb() (get_ub()
 * for a maximization), kInfeasible if the node is empty, kStopTime if
 * dblMaxTime has stopped the dual (whose bound is valid all the same),
 * kLowPrecision for a leaf that is not solved, kUnbounded if a direction of
 * recession of a problem with no integer variable is found, kError as
 * FASTQPAMILPSolver does. A node whose point is a leaf solved better than
 * the cutoff has a true solution [see has_true_var_solution()], solved
 * again to dblFQPostOptTol [see intFQPostSolve], which is also the solution
 * of the Solver; the other nodes have none. The FAST-QPA iterations of the
 * node are given by get_elapsed_iterations(). */

class FASTQPARelaxationSolver : public FASTQPAMILPSolver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types of FASTQPARelaxationSolver
 * @{ */

 /// name of the Collection of the data of every depth in the
 /// GlobalInformation
 /** The Collection< std::shared_ptr< const FQDepthData > > that holds the
  * data of every depth of the problems of all the FASTQPARelaxationSolver
  * sharing a GlobalInformation, each under a key that is a hash of what the
  * data depend on (the sizes, the number of shifted integer variables,
  * whether the continuous ones are shifted, dblFQEpsFactor, dblFQPDTol, the
  * order of the variables, \f$ Q + E \f$ and A), the data being checked to
  * be those of the problem before they are used [see
  * FQDepthData::same_source()]. */

 static constexpr const char * str_FQDepthData = "FASTQPADepthData";

/** @} ---------------------------------------------------------------------*/
/*------------------- CONSTRUCTING AND DESTRUCTING -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing FASTQPARelaxationSolver
 * @{ */

 /// void constructor
 FASTQPARelaxationSolver( void );

 /// destructor
 ~FASTQPARelaxationSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of FASTQPAMILPSolver that are redefined
 * @{ */

 /// sets the Block, forgetting the node if it is another one
 void set_Block( Block * block ) override;

 /// clears the problem, and with it the state of the path
 void clear_problem( unsigned int what ) override;

 /// loads the problem from the Block, the path to be recomputed
 void load_problem( void ) override;

 /// returns the number of FAST-QPA iterations of the last node
 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_qp_it );
  }

 /// the State of the last node evaluated, nullptr if none
 /** A FASTQPARelaxationSolverState with the multipliers and the
  * active-set estimates of the depth of the node and of the point it has
  * evaluated. */

 [[nodiscard]] State * get_State( void ) const override;

 /// gives the State of a node, to be used by the next compute()
 /** The node is the current one, i.e., the father of the node of the next
  * compute(): its multipliers and active sets become those of the entries
  * of the path of their depths when the next compute() starts, i.e., the
  * start of the dual of the child. A State that is not a
  * FASTQPARelaxationSolverState, or whose number of rows is not that of
  * the problem, is ignored. */

 void put_State( const State & state ) override;

 /// gives the State of a node, to be used by the next compute()
 /** As put_State( const State & ), moving the State. */

 void put_State( State && state ) override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS OF RelaxationSolver -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of the RelaxationSolver trait
 * @{ */

 /// applies a Change to the state of the solver [see the class comment]
 /** AbstractChange::eFixX, eUnfixX, eChgLB and eChgUB of the integer
  * variables, alone or in a GroupChange, are applied to the path of the
  * solver, and never to the Block; any other Change is applied to the
  * Block. Throws std::invalid_argument on a Change out of the order of
  * the integer variables, or on a change of the bounds of a continuous
  * variable. */

 Change * apply( Change * chg , bool doUndo = false ) override;

 /// the Changes generating the children of the last node evaluated
 /** The near and the far side of the next variable, then the tail of the
  * side, as described in the class comment; empty for a leaf solved or
  * pruned, and for a node that has not been evaluated. */

 std::vector< Change * > branch( void ) override;

 /// gives the GlobalInformation, which forgets what was cached of the old
 void set_global_information( GlobalInformation * gi ) override;

 /// true if the last node has a leaf solved better than the cutoff
 [[nodiscard]] bool has_true_var_solution( void ) override {
  return( f_has_sol );
  }

 /// the value of the true solution for a maximization, - infinity if none
 [[nodiscard]] OFValue get_true_lb( void ) override;

 /// the value of the true solution for a minimization, + infinity if none
 [[nodiscard]] OFValue get_true_ub( void ) override;

 /// writes the true solution in the Variable of the Block
 void get_true_var_solution( Configuration * solc = nullptr ) override {
  get_var_solution( solc );
  }

 /// the Solution of the true solution, read from the Block under lock
 Solution * get_true_solution( Configuration * solc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// evaluates the current node [see the class comment]
 int guts_of_compute( void ) override;

 /// the data of every depth, from the GlobalInformation if there
 std::shared_ptr< const FQDepthData > depth_data( void ) override;

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE PART --------------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE TYPES -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the interval of an integer variable set by the Changes
 struct Side
 {
  double lo = - Inf< double >();  ///< the lower bound set, if any
  double hi = Inf< double >();    ///< the upper bound set, if any
  char kind = 0;  ///< 0 not a side, 1 a side below, 2 a side above
  };

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// computes the order of the variables if it is not known
 /** Converts the problem, as compute() would do, if it has changed, and
  * gives the internal index of each column; returns false if there is no
  * problem yet. */
 bool sync_order( void );

 /// the internal index of the variable \p var, which must be in the Block
 [[nodiscard]] int internal_of( const ColVariable * var ) const;

 /// the column of the variable \p var in the MILPSolver, for the messages
 [[nodiscard]] std::string column_of( const ColVariable * var ) const;

 /// throws if the internal index of \p var is known and is not \p k
 void check_order( const ColVariable * var , int k , const char * what );

 /// recomputes the path along the fixings, and gives the pending State
 void materialize( void );

 /// true if the GlobalInformation allows local tightenings
 bool local_fixing_allowed( void );

 /// the Collection of the data of every depth, nullptr if none
 std::shared_ptr< Collection< std::shared_ptr< const FQDepthData > > >
 depth_collection( void );

 /// the key of the data of every depth of the current problem
 [[nodiscard]] std::string depth_key( void ) const;

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 // the node, by the variables of the Block

 /// the fixed variables, in the order they have been fixed, and the values
 std::vector< std::pair< const ColVariable * , double > > v_fix;

 /// the interval of each integer variable that a Change has set
 std::unordered_map< const ColVariable * , Side > m_side;

 // the path [see FQPath]

 FQPath f_P;        ///< the entries of the depths
 int f_valid = -1;  ///< the entries 0 ... f_valid of f_P are those of the
                    ///< fixings f_P.fix[ 0 ... f_valid - 1 ], none if -1
 bool f_order_ok = false;     ///< true if v_iperm is that of the problem
 std::vector< int > v_iperm;  ///< the internal index of each column

 /// the State to give to the entries at the next compute()
 std::unique_ptr< FASTQPARelaxationSolverState > f_pending;

 // what the last compute() has found, which branch() and get_State() read

 int f_kind = 0;      ///< 0 none, 1 a root, 2 a side
 int f_d = 0;         ///< the depth of the node
 char f_sk = 0;       ///< the kind of the side [see Side]
 double f_lo = 0;     ///< the interval of the side
 double f_hi = 0;     ///< ...
 double f_r = 0;      ///< the point evaluated
 bool f_empty = false;       ///< the node is empty
 bool f_pt_pruned = false;   ///< the bound of the point reaches the cutoff
 bool f_pt_unsolved = false; ///< the point is a leaf that is not solved
 bool f_tail_empty = true;   ///< the side is its point alone
 bool f_tail_cut = false;    ///< the tail can be closed by the incumbent

 // the GlobalInformation, as cached

 /// the flags of the GlobalInformation, if any
 std::shared_ptr< Collection< std::atomic< bool > > > f_lfa_cells;

 /// the flag of the local tightenings, nullptr if none
 std::atomic< bool > * f_lfa_cell = nullptr;

 /// the Collection of the data of every depth, if any
 std::shared_ptr< Collection< std::shared_ptr< const FQDepthData > > >
  f_dd_cells;

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( FASTQPARelaxationSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif /* FASTQPARelaxationSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File FASTQPARelaxationSolver.h -------------------*/
/*--------------------------------------------------------------------------*/
