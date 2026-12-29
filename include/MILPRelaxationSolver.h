/*--------------------------------------------------------------------------*/
/*----------------------- File MILPRelaxationSolver.h ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the MILPRelaxationSolver class, the base of the back-ends
 * of MILPSolver that makes each of them a RelaxationSolver [see
 * ChangeSolver.h]: a branch-and-bound driver such as BranchAndXSolver has
 * the back-end solve the relaxation of the Block at each node, the
 * continuous one if its ComputeConfig sets MILPSolver::intRelaxIntVars, and
 * branch upon the integer variables that are fractional in its solution;
 * and for the Change of its children, the class MILPRelaxationChange.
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

#ifndef __MILPRELAXATIONSOLVER_H
 #define __MILPRELAXATIONSOLVER_H
/* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

#include "AbstractChange.h"

#include "BranchingRule.h"

#include "ChangeSolver.h"

#include "MILPSolver.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS MILPRelaxationChange ------------------------*/
/*--------------------------------------------------------------------------*/
/// the Change of a child of a MILPRelaxationSolver
/** An AbstractChange (AbstractChange::eChgLB, eChgUB or eFixX of an integer
 * variable) that also records the branching it comes from, i.e., the column
 * branched upon, the direction (0 "down", 1 "up"), how far its value moves
 * and the bound of the father, so that the bound of the child is an
 * observation of the pseudocosts [see
 * MILPRelaxationSolver::intBranchEstimate], and the depth of the node it
 * leads to [see MILPRelaxationSolver::intPumpFreq]. The undo that
 * MILPRelaxationSolver::apply() gives of a Change with a depth is a
 * MILPRelaxationChange with the depth of the father and no branching, that
 * of any other one a plain AbstractChange; neither record is serialized. */

class MILPRelaxationChange : public AbstractChange
{
 public:

 /// the branching that a child comes from
 struct Branching {
  std::size_t col;  ///< the column branched upon
  int dir;          ///< 0 "down", 1 "up"
  double moved;     ///< how far its value moves, > 0
  double node;      ///< the bound of the father
  };

 /// constructor: an empty AbstractChange, to be filled or deserialize()-d
 MILPRelaxationChange( void ) : AbstractChange() {}

 /// constructor: an AbstractChange and the branching it comes from
 MILPRelaxationChange( int type , std::vector< double > && data ,
		       std::vector< AbstractPath > && paths ,
		       const Branching & b )
  : AbstractChange( type , std::move( data ) , std::move( paths ) ) ,
    f_branching( b ) {}

 /// constructor: an AbstractChange, the branching it comes from, if any,
 /// and the depth of the node it leads to
 MILPRelaxationChange( int type , std::vector< double > && data ,
		       std::vector< AbstractPath > && paths ,
		       const std::optional< Branching > & b , int depth )
  : AbstractChange( type , std::move( data ) , std::move( paths ) ) ,
    f_branching( b ) , f_depth( depth ) {}

 /// the branching the Change comes from, if recorded
 [[nodiscard]] const std::optional< Branching > & get_branching( void )
  const { return( f_branching ); }

 /// the depth of the node the Change leads to, if recorded
 [[nodiscard]] const std::optional< int > & get_depth( void ) const {
  return( f_depth );
  }

 private:

 std::optional< Branching > f_branching;  ///< the branching, if any
 std::optional< int > f_depth;            ///< the depth, if any

 SMSpp_insert_in_factory_h;

 };  // end( class( MILPRelaxationChange ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS MILPRelaxationSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a MILPSolver as the RelaxationSolver of a branch-and-bound driver
/** The MILPRelaxationSolver is the base of the back-ends of MILPSolver
 * (GRBMILPSolver, CPXMILPSolver, HiGHSMILPSolver, SCIPMILPSolver,
 * DAQPMILPSolver and all the others), which makes each of them a
 * RelaxationSolver [see ChangeSolver.h], that a branch-and-bound driver such
 * as BranchAndXSolver finds in its BlockSolverConfig, and a BranchEstimator
 * [see BranchingRule.h]. The relaxation of a node is the problem that the
 * back-end solves, with its own Modification, warm start and parameters:
 * with MILPSolver::intRelaxIntVars == 1 in its ComputeConfig it is the
 * continuous relaxation, which is the use the class is meant for, while
 * with intRelaxIntVars == 0 the back-end solves the node to optimality, the
 * relaxation being then the problem itself, whose solution is a true one.
 * Nothing of the solve of the back-end is changed, hence a back-end that is
 * not driven as a RelaxationSolver solves exactly as a MILPSolver; and a
 * back-end can redefine the methods of the RelaxationSolver with features
 * of its own.
 *
 * A branching is an AbstractChange [see MILPRelaxationChange] on an
 * integer variable: a change of its lower or upper bound
 * (AbstractChange::eChgLB and eChgUB), or its fixing (AbstractChange::eFixX)
 * when its type alone bounds it within the two integers around its value, a
 * binary one, say. The bounds that a branching reads are those of the
 * problem: a OneVarConstraint of a Block out of it, or relaxed, is not a
 * bound of the column [see MILPSolver::cast_bound()], hence it does not
 * turn a branching into a fixing or the other way round, and the undo of a
 * branching never brings it into the column [see node_bounds() and
 * side_bound()]. If the back-end can write the bounds of a column in the
 * solver only [see MILPSolver::write_col_bounds()], as GRBMILPSolver,
 * CPXMILPSolver, HiGHSMILPSolver, SCIPMILPSolver and the back-ends that
 * change their data in place do, apply() applies these Changes, as well as
 * eUnfixX, to the bounds of the column in the solver, intersected with those
 * of the Block, with no Modification and no change of the Block, as
 * ChangeSolver::apply() allows; the undo Change is the one that
 * AbstractChange::apply() would give, so that it brings back the same
 * bounds whether it is applied in the solver or to the Block, and the
 * bounds of the solver are carried by its State [see MILPSolverState].
 * Otherwise apply() applies the Change to the Block, whose Modification
 * reaches the back-end as any other change of a bound; then the bound of an
 * integer variable whose type does not bound it is that of its
 * BoxConstraint (one with infinite sides will do), or of its LBConstraint
 * and UBConstraint, which branch() changes, and the same holds for any other
 * Solver that the driver gives the Change to. Each RelaxationSolver of the
 * driver applies the Change, so that with two of them on the same Block the
 * bound is written twice, which does no harm.
 *
 * The bound of a node is that of the back-end, get_lb() for a minimization
 * and get_ub() for a maximization, which after kCutOff is beyond the cutoff
 * that the driver gives before each evaluation (dblUpCutOff or
 * dblLwCutOff), and which GRBMILPSolver, CPXMILPSolver, HiGHSMILPSolver,
 * SCIPMILPSolver and DAQPMILPSolver replace with the safe bound of
 * MILPSolver::intSafeBound when they compute it. The primal solution is read
 * by column [see MILPSolver::get_col_solution()] when it is first needed
 * after compute(). If every integer variable is within the
 * MILPSolver::dblIntFeasTol of an integer in the solution of a kOK solve,
 * the node has a true solution [see has_true_var_solution()], the solution
 * itself with its integer variables rounded, whose value is that of the
 * relaxation, and branch() returns no Change. Otherwise, with
 * intRoundRelaxation, the solution of a kOK solve with its integer
 * variables rounded is a true solution of the node if it is feasible [see
 * round_solution()], which does not solve the node; and branch() returns
 * the two children of the candidate that intBranchStrategy chooses among
 * the fractional integer variables, the most fractional first [see
 * BranchingRule], the one whose side is nearer to the value of the variable
 * first: the "down" child, \f$ x_j \leq \lfloor \hat{x}_j \rfloor \f$, and
 * the "up" one, \f$ x_j \geq \lceil \hat{x}_j \rceil \f$. With
 * intBranchEstimate the estimates of the two children are given by
 * branch_estimates(), in the same order.
 *
 * With intRoundRelaxation == 2, if the rounding of the solution of a kOK
 * solve is not a true solution, compute() runs the feasibility pump on the
 * relaxation of the node [see pump()], whose costs are written in the
 * solver only [see MILPSolver::write_obj_coefs()], with no Modification:
 * the Block, its Objective and the other Solver see nothing. A point that
 * the pump finds is a true solution as the rounding is; after the pump the
 * costs and the State of the back-end are given back and the relaxation is
 * solved again, so that the bound, the solution, the duals and the State of
 * the node are those of the relaxation.
 *
 * The State of a node is that of the back-end [see MILPSolver::get_State()
 * and MILPSolverState], e.g., the basis of the last solve of GRBMILPSolver
 * or CPXMILPSolver, or the working set of DAQPMILPSolver: the driver gives
 * it back to a node whose father is not the node last evaluated [see
 * BranchAndXSolver::intNodeState], while down the tree the back-end starts
 * from its own last solve. GRBMILPSolver and CPXMILPSolver start a QP from a
 * basis only with the simplex method, which their ComputeConfig has to ask
 * for (Method 1 and CPXPARAM_QPMethod 2, the dual simplex), since their
 * default method for a QP does not use it. Strong branching starts each
 * child from the State of the node, and leaves the back-end with it
 * afterwards. In a parallel exploration each worker has its own back-end on
 * its copy of the Block. */

class MILPRelaxationSolver : public MILPSolver , public RelaxationSolver ,
			     public BranchEstimator
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types of MILPRelaxationSolver
 * @{ */

 /// the possible values of intBranchStrategy [see BranchingRule]
 enum branch_strategy {
  /// the most fractional variable
  eMostFractional = BranchingRule::eMostFractional ,
  /// the best of intStrongCands by strong branching
  eStrongBranching = BranchingRule::eStrongBranching ,
  /// the best of intStrongCands by strBranchModel
  eLearned = BranchingRule::eLearned
  };

 /// public enum for the int algorithmic parameters
 /** Public enum describing the algorithmic parameters of int type that
  * MILPRelaxationSolver has in addition to these of MILPSolver:
  *
  * - intBranchStrategy [eMostFractional]: how the variable to branch upon
  *   is chosen among the fractional integer ones [see branch_strategy]:
  *   with eStrongBranching the relaxations of both children of each of the
  *   intStrongCands most fractional ones are solved, and the one with the
  *   largest product of the improvements of the bound is chosen, a child
  *   found empty counting as an infinite improvement; with eLearned the one
  *   that the model of strBranchModel scores best;
  *
  * - intStrongCands [10]: the number of candidates of eStrongBranching and
  *   of eLearned;
  *
  * - intBranchEstimate [0]: whether branch_estimates() gives the estimates
  *   of the children of each branch() [see PseudoCosts]: 0 gives none, and
  *   1 gives those of the pseudocosts, which are learned out of the bounds
  *   of the children;
  *
  * - intRoundRelaxation [1]: whether a solution of the relaxation with a
  *   fractional integer variable is turned into a true solution: 0 does
  *   not, 1 rounds it [see round_solution()], and 2 rounds it and, if the
  *   rounding is not a true solution, runs the feasibility pump [see
  *   pump()]. A back-end that cannot write the costs in the solver only
  *   [see MILPSolver::can_write_obj_coefs()], or an Objective that is not
  *   linear, takes 2 as 1, and says so once in the log. The value at the
  *   load decides whether the pump has the reserved columns of the general
  *   integer variables and the row of the cutoff [see reserved_slots()].
  *   FASTQPARelaxationSolver, whose nodes have true solutions of their own,
  *   ignores it;
  *
  * - intPumpIter [50]: the iterations of one feasibility pump;
  *
  * - intPumpFreq [0]: the nodes where the feasibility pump runs: 0 the
  *   root only, k > 0 those whose depth is a multiple of k, the depth being
  *   that of the last MILPRelaxationChange with a depth applied [see
  *   MILPRelaxationChange::get_depth()], 0 if none;
  *
  * - intPumpPerturb [10]: how many components of the rounding the
  *   feasibility pump moves when the rounding repeats the previous one. */

 enum int_par_type_MRS {
  intBranchStrategy = intLastAlgParMILP ,  ///< how the variable is chosen
  intStrongCands ,                         ///< candidates of strong branching
  intBranchEstimate ,                      ///< the estimates of the children
  intRoundRelaxation ,                     ///< whether the solution is rounded
  intPumpIter ,                            ///< iterations of the pump
  intPumpFreq ,                            ///< depth frequency of the pump
  intPumpPerturb ,                         ///< components moved by the pump
  intLastAlgParMRS  ///< first allowed new int parameter for derived classes
  };

 /// public enum for the double algorithmic parameters
 /** Public enum describing the algorithmic parameters of double type that
  * MILPRelaxationSolver has in addition to these of MILPSolver:
  *
  * - dblPumpAlpha [1]: the initial weight \f$ \alpha \f$ of the Objective
  *   in the costs of the feasibility pump [see pump()], 0 for the pump
  *   with no Objective;
  *
  * - dblPumpAlphaDecay [0.9]: the factor by which the feasibility pump
  *   multiplies \f$ \alpha \f$ at each iteration. */

 enum dbl_par_type_MRS {
  dblPumpAlpha = dblLastAlgParMILP ,  ///< initial weight of the Objective
  dblPumpAlphaDecay ,                 ///< its factor at each iteration
  dblLastAlgParMRS  ///< first allowed new double parameter for derived classes
  };

 /// public enum for the string algorithmic parameters
 /** Public enum describing the algorithmic parameters of string type that
  * MILPRelaxationSolver has in addition to these of MILPSolver:
  *
  * - strStrongLog [""]: the file to which eStrongBranching appends the data
  *   of the candidates [see StrongBranching::write_log()], none if empty;
  *
  * - strBranchModel [""]: the file of the model of eLearned [see
  *   LearnedBranching];
  *
  * - strEstimateModel [""]: the file of the priors of the pseudocosts with
  *   intBranchEstimate == 1 [see LearnedPseudoCosts]; with none, a variable
  *   never branched upon takes the mean of the pseudocosts of the others.
  *
  * The features of a candidate [see BranchingFeatures] are its value (also
  * as the second point), its position among the integer columns, and no
  * cost; the id of a candidate is its column. */

 enum str_par_type_MRS {
  strStrongLog = strLastAlgParMILP ,  ///< the file of the strong branching
  strBranchModel ,                    ///< the file of the model of eLearned
  strEstimateModel ,                  ///< the priors of the pseudocosts
  strLastAlgParMRS  ///< first allowed new string parameter for derived classes
  };

/** @} ---------------------------------------------------------------------*/
/*------------------- CONSTRUCTING AND DESTRUCTING -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing MILPRelaxationSolver
 * @{ */

 /// void constructor
 MILPRelaxationSolver( void ) : MILPSolver() , RelaxationSolver() {}

 /// destructor: does nothing
 ~MILPRelaxationSolver() override = default;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of MILPSolver that are redefined
 * @{ */

 /// sets the Block, forgetting the pseudocosts and the last node
 void set_Block( Block * block ) override;

 /// the compute() of MILPSolver, the solution then to be read
 /** Besides MILPSolver::compute(), the bound of a child just after its
  * father branched is recorded as an observation of the pseudocosts [see
  * intBranchEstimate]; the solution is read when first needed [see
  * has_true_var_solution() and branch()], unless the feasibility pump runs
  * [see intRoundRelaxation and intPumpFreq], which reads it at once. The
  * status is that of the relaxation, solved again after the pump if it has
  * run. */

 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters
 * @{ */

 using MILPSolver::set_par;  // keep the other set_par() visible
 using MILPSolver::get_int_par;
 using MILPSolver::get_dbl_par;
 using MILPSolver::get_str_par;

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( MILPSolver::get_num_int_par() + intLastAlgParMRS -
	  intLastAlgParMILP );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( MILPSolver::get_num_dbl_par() + dblLastAlgParMRS -
	  dblLastAlgParMILP );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( MILPSolver::get_num_str_par() + strLastAlgParMRS -
	  strLastAlgParMILP );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type par )
  const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type par )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type par )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS OF RelaxationSolver -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of the RelaxationSolver trait
 * @{ */

 /// applies the Change in the solver or to the Block, and records a
 /// branching and a depth, if any [see the class comment and
 /// MILPRelaxationChange]
 Change * apply( Change * chg , bool doUndo = false ) override;

 /// the two children of the variable chosen [see the class comment]
 /** Empty if the last compute() has not solved the node or has found a
  * true solution. */

 std::vector< Change * > branch( void ) override;

 /// the estimates of the children of the last branch() [see
 /// intBranchEstimate], none if intBranchEstimate == 0
 [[nodiscard]] std::vector< double > branch_estimates( void ) override {
  return( f_estimates );
  }

 /// true if every integer variable is integer in the solution, or if its
 /// rounding is feasible [see round_solution()]
 [[nodiscard]] bool has_true_var_solution( void ) override {
  read_solution();
  return( f_integral || f_rounded );
  }

 /// eRelaxationSolution if every integer variable is integer in the
 /// solution, otherwise eRoundedSolution if its rounding is feasible and
 /// eHeuristicSolution if the feasibility pump has found the true solution
 /// [see intRoundRelaxation], eNoTrueSolution if there is none
 [[nodiscard]] int get_true_solution_source( void ) override {
  read_solution();
  if( f_integral )
   return( eRelaxationSolution );
  if( ! f_rounded )
   return( eNoTrueSolution );
  return( f_pumped ? eHeuristicSolution : eRoundedSolution );
  }

 /// the value of the true solution for a maximization, - infinity if none
 [[nodiscard]] OFValue get_true_lb( void ) override {
  read_solution();
  if( f_integral )
   return( f_value );
  return( f_rounded ? f_round_value : - Inf< OFValue >() );
  }

 /// the value of the true solution for a minimization, + infinity if none
 [[nodiscard]] OFValue get_true_ub( void ) override {
  read_solution();
  if( f_integral )
   return( f_value );
  return( f_rounded ? f_round_value : Inf< OFValue >() );
  }

 /// writes the true solution, its integer variables rounded, in the Block
 void get_true_var_solution( Configuration * solc = nullptr ) override;

 /// the Solution of the true solution, read from the Block under lock
 Solution * get_true_solution( Configuration * solc = nullptr ) override;

 /// the reserved columns of the feasibility pump at the last load
 /** One per integer column in the distance [see reserved_slots()]. */
 [[nodiscard]] int get_num_pump_cols( void ) const { return( f_pump_cols ); }

 /// the reserved rows of the feasibility pump at the last load
 /** Two per column of the pump and that of the cutoff, if any [see
  * reserved_slots()]. */
 [[nodiscard]] int get_num_pump_rows( void ) const { return( f_pump_rows ); }

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// reads the solution of the last compute(), if not read yet: f_x,
 /// f_value, v_int_col, v_int_var and f_integral, and with
 /// intRoundRelaxation its rounding [see round_solution()]
 /** What it reads of the Block (the integrality of the variables, and for
  * the rounding their bounds, the Objective and the rows) it reads under
  * the read lock of the Block, unless the Solver owns it already; if the
  * Block is lock()-ed by another entity of the same thread,
  * std::runtime_error is thrown, as by get_true_solution(). The same holds
  * for branch(), which reads the bounds and the paths of the variables,
  * while apply() leaves to the Block a Change it cannot read it for. */
 void read_solution( void );

 /// rounds \p from, a solution of the relaxation, into \p x, and tells
 /// whether \p x is a true solution
 /** Called only on the solution of a kOK solve, since a solve stopped early
  * (kStopTime, kStopIter, kLowPrecision, ...) leaves rows that are not
  * those of the relaxation unchecked, with the Block read_lock()-ed. Each
  * integer variable that is not integer in \p from (within dblIntFeasTol or
  * not) takes the integer nearest to its value within its bounds in the
  * node [see node_bounds()], the others keep theirs; \p x is left empty if
  * a variable has no integer within its bounds, or if the rows are not
  * checked (see below). The point is a true solution, in f_round_x with its
  * value in f_round_value and f_rounded true, if the value of the point is
  * better than the cutoff (dblUpCutOff for a minimization, dblLwCutOff for
  * a maximization) and not better than \p bound, the bound of the node
  * [see node_bound()], and each row of the problem with a variable whose
  * value changes, which has to be one of a LinearFunction or of a
  * DQuadFunction (a QuadFunction included), has its activity \f$ a \f$
  * within its sides \f$ [ l , u ] \f$ up to
  * \f[
  *  \max \{ l - a , a - u \} \leq \varepsilon
  * \f]
  * with \f$ \varepsilon \f$ the dblFAccSol of the back-end, its absolute
  * primal feasibility tolerance; the other rows, and the bounds of the
  * continuous variables, are as in the relaxation. A value better than the
  * bound, which the tolerances allow, would be taken by a driver such as
  * BranchAndXSolver for a contradictory certificate of the node, whatever
  * its own tolerance. The value is that of the Objective at the point, the
  * Objective of each sub-Block with its weight [see
  * MILPSolver::objective_weight()], the rows with their constraints weights
  * [see MILPSolver::constraints_weight()]. There is no true solution if
  * the Objective has a Function of another type, if an enforced
  * ConeConstraint has a variable whose value changes (a cone is not
  * checked), or if the Block separates rows of the problem
  * (intRelaxIntVars == 2 or intCutSepPar != 0), which the point may
  * violate. The cost is one pass over the nonzeros of the rows of the
  * variables whose value changes and over those of the Objective, with no
  * call to the back-end. */

 bool round_solution( const std::vector< double > & from , double bound ,
		     std::vector< double > & x );

 /// the feasibility pump, run by compute() if the rounding of a kOK solve
 /// is not a true solution [see intRoundRelaxation]
 /** Starting from \f$ \tilde{x} \f$, the rounding of the solution of the
  * relaxation [see round_solution()], each iteration solves the relaxation
  * of the node as
  * \f[
  *  \min \; ( 1 - \alpha ) \Delta( x ) + \alpha
  *  \frac{ \sqrt{ | L | + | U | + | G | } }{ \| c \| } c^\top x
  * \f]
  * with the costs written in the solver only [see
  * MILPSolver::write_obj_coefs()], where \f$ c \f$ are the costs of the
  * Objective as minimized, \f$ \alpha \f$ starts at dblPumpAlpha and is
  * multiplied by dblPumpAlphaDecay at each iteration, and
  * \f[
  *  \Delta( x ) = \sum_{ j \in L } ( x_j - l_j ) +
  *                \sum_{ j \in U } ( u_j - x_j ) + \sum_{ j \in G } d_j
  * \f]
  * is the distance from \f$ \tilde{x} \f$ of the integer variables at
  * their lower bound \f$ l_j \f$ (L) or at their upper one \f$ u_j \f$
  * (U) in \f$ \tilde{x} \f$, within the node, the binary ones among
  * them, and of those strictly within their bounds (G), each with a
  * reserved column \f$ d_j \geq 0 \f$ and two reserved rows
  * \f$ x_j - d_j \leq \tilde{x}_j \f$ and
  * \f$ - x_j - d_j \leq - \tilde{x}_j \f$ [see reserved_slots()],
  * written in the solver only. A variable rounded strictly within its
  * bounds that has no column, since the back-end cannot write them,
  * intRoundRelaxation has been set to 2 after the load (which the log says
  * once), or all are taken (by dynamic variables added after the load), is
  * not in the distance, and is rounded anew at each iteration. With an
  * incumbent, i.e., a finite dblUpCutOff \f$ \bar{z} \f$ (dblLwCutOff for a
  * maximization), the reserved row
  * \f$ c^\top x \leq \bar{z} - \gamma - \delta \f$ is also written,
  * \f$ \gamma \f$ being the constant of the Objective and
  * \f$ \delta \f$ the accuracy at \f$ \bar{z} \f$ [see
  * MILPSolver::objective_slack()], so that the pump looks for a solution
  * better than the incumbent. The columns and rows are inert again at
  * the end of the pump. The solution of
  * each iteration is rounded and checked as by round_solution(), with the
  * bound of the node before the pump; the pump ends at the first true
  * solution, after intPumpIter iterations, at a solve that does not end
  * kOK (as one that the row of the cutoff makes empty), when no variable
  * is in the distance, or when the back-end can no longer write the
  * reserved rows (HiGHSMILPSolver once its interior point has run). If the
  * rounding repeats the previous one, the intPumpPerturb components with
  * the largest \f$ | x_j - \tilde{x}_j | > 0 \f$ move by one towards
  * \f$ x_j \f$; if
  * it repeats an older one, with an \f$ \alpha \f$ within 0.005 of that of
  * then, each component moves if
  * \f$ | x_j - \tilde{x}_j | + \max \{ \rho_j , 0 \} > 0.5 \f$, with
  * \f$ \rho_j \f$ uniform in \f$ [ -0.3 , 0.7 ] \f$ from a generator of
  * fixed seed. The solves of the pump have no dblUpCutOff or dblLwCutOff,
  * their Objective not being that of the problem; the row of the cutoff
  * takes their place. The pump runs if the Objective is linear [see
  * objective_costs()], and assumes that the Block does not change
  * meanwhile.
  *
  * The pump and the solve of the relaxation after it are within the
  * dblMaxTime of compute(), which counts from its start for all of them
  * [see MILPSolver::time_left()]: with \f$ s \f$ the seconds compute()
  * has taken when the pump starts and \f$ r = \max \{ s , T / 10 \} \f$,
  * T being dblMaxTime, the solves of the pump are given what is left of T
  * minus \f$ r \f$, which is kept for the solve of the relaxation, started
  * from its State; the pump does not start if no more than \f$ r \f$
  * seconds are left, and stops when the time it is given is over. */

 void pump( void );

 /// the costs \p c of the Objective by column, the weights comprised [see
 /// MILPSolver::objective_weight()], 0 on the columns of the back-end
 /** False if the Function of an FRealObjective is not a LinearFunction or a
  * DQuadFunction with no quadratic term, or has a Variable that is not a
  * column; called with the Block read_lock()-ed. */

 bool objective_costs( std::vector< double > & c ) const;

 /// whether the feasibility pump runs at the node [see intPumpFreq]
 [[nodiscard]] bool pump_here( void ) const {
  return( ( f_round == 2 ) && ( f_pump_iter > 0 ) &&
	  ( f_pump_freq ? f_depth % f_pump_freq == 0 : f_depth == 0 ) );
  }

 /// says once in the log why intRoundRelaxation 2 is taken as 1
 void pump_warn( const std::string & why );

 /// the reserved columns and rows, those of the feasibility pump after
 /// those of MILPSolver [see pump()]
 /** The pump takes, after those of MILPSolver::reserved_slots(), with
  * intRoundRelaxation 2, intRelaxIntVars 1, no intCutSepPar and a back-end
  * that can write the costs and the reserved columns and rows in the
  * solver only [see MILPSolver::can_write_obj_coefs() and
  * MILPSolver::can_write_reserved_slots()], \f$ n_I \f$ columns and
  * \f$ 2 n_I + 1 \f$ rows, where \f$ n_I \f$ is the number of the
  * integer columns whose bounds in the Block [see
  * MILPSolver::block_bounds()] are more than 1 apart at the load: a column
  * \f$ d \f$ and two rows for each, and the row of the cutoff; none
  * otherwise. A class derived from MILPRelaxationSolver adds its own after
  * them. */

 std::pair< int , int > reserved_slots( void ) override;

 /// the bound of the node: get_lb() for a minimization, get_ub() for a
 /// maximization
 [[nodiscard]] double node_bound( void ) {
  return( f_max ? get_ub() : get_lb() );
  }

 /// the bounds of \p var in the node: those of the problem [see
 /// MILPSolver::get_problem_bounds()], i.e., of its type, restricted by its
 /// OneVarConstraint of a Block of the problem that are not relaxed and by
 /// the bounds in the solver only, and its fixing; \p con tells whether it
 /// has a Constraint of the lower and of the upper bound [see side_bound()]
 [[nodiscard]] std::array< double , 2 > node_bounds(
		   const ColVariable & var , std::array< bool , 2 > & con ) const;

 /// applies \p chg in the solver, if it can, or to the Block
 Change * apply_change( Change * chg , bool doUndo );

 /// applies \p chg to the bounds in the solver only, if it is a Change of
 /// the bounds of a column that the back-end can write there, giving its
 /// undo in \p undo if \p doUndo; false, with nothing done, otherwise
 bool apply_in_solver( Change * chg , bool doUndo , Change * & undo );

 /// the first BoxConstraint, or LBConstraint (UBConstraint if \p ub), of
 /// \p var that is a bound of the problem [see MILPSolver::cast_bound()]
 /// and is not relaxed; nullptr if there is none
 [[nodiscard]] OneVarConstraint * side_bound( const ColVariable & var ,
					      bool ub ) const;

 /// the side of \p var that a branching changes, the upper one if \p ub,
 /// i.e., that of side_bound(); infinite if there is none
 [[nodiscard]] double change_side( const ColVariable & var , bool ub ) const;

 /// the fraction of the integer variables fixed in the node
 [[nodiscard]] double fixed_fraction( void ) const;

 /// the fractional integer columns, as BranchCandidate, the most
 /// fractional first
 [[nodiscard]] std::vector< BranchCandidate > candidates( void ) const;

 /// the two children of the candidate, the "down" one first, whose father
 /// has bound \p node
 [[nodiscard]] std::array< Change * , 2 > children(
				  const BranchCandidate & bc , double node );

 /// the bounds of the children of the candidates, for strong branching,
 /// each one solved from \p state, if any
 [[nodiscard]] BranchingRule::Evaluator evaluator(
				const std::vector< BranchCandidate > & cands ,
				const std::shared_ptr< const State > & state );

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED FIELDS -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// the choice of the variable and the estimates of the children
 BranchingRule f_rule;

 // the integer columns

 /// the columns of the integer variables, in increasing order
 std::vector< int > v_int_col;

 /// the integer variables, by the positions in v_int_col
 std::vector< const ColVariable * > v_int_var;

 // what the last compute() has found

 int f_status = kError;      ///< its status
 bool f_max = false;         ///< whether it is a maximization
 bool f_read = true;         ///< whether its solution has been read
 OFValue f_value = 0;        ///< the value of the solution
 std::vector< double > f_x;  ///< the solution, by column, if any
 bool f_integral = false;    ///< whether it is a true one

 // its rounding [see round_solution()], or the point of the pump [see
 // pump()]

 int f_round = 1;                   ///< the value of intRoundRelaxation
 bool f_rounded = false;            ///< whether it is a true solution
 bool f_pumped = false;             ///< whether the pump has found it
 OFValue f_round_value = 0;         ///< its value
 std::vector< double > f_round_x;   ///< the point, by column

 // the feasibility pump [see pump()]

 int f_pump_iter = 50;              ///< the value of intPumpIter
 int f_pump_freq = 0;               ///< the value of intPumpFreq
 int f_pump_perturb = 10;           ///< the value of intPumpPerturb
 double f_pump_alpha = 1;           ///< the value of dblPumpAlpha
 double f_pump_decay = 0.9;         ///< the value of dblPumpAlphaDecay
 int f_depth = 0;                   ///< the depth of the node
 bool f_pump_warned = false;        ///< whether pump_warn() has said it
 bool f_slots_warned = false;       ///< whether the pump has said it runs
                                    ///< without its columns
 int f_pump_col0 = 0;               ///< its first reserved column, from
                                    ///< MILPSolver::first_reserved_col()
 int f_pump_row0 = 0;               ///< its first reserved row, from
                                    ///< MILPSolver::first_reserved_row()
 int f_pump_cols = 0;               ///< its reserved columns
 int f_pump_rows = 0;               ///< its reserved rows
 std::mt19937 f_pump_rng;           ///< the generator of the restarts

 /// the branching of the Change applied last, whose child the next
 /// compute() solves [see MILPRelaxationChange]
 std::optional< MILPRelaxationChange::Branching > f_pending;

 /// the estimates of the children of the last branch()
 std::vector< double > f_estimates;

 /// the variables fixed in the solver only, with the bounds in the solver
 /// only that they had before, if any [see apply_in_solver()]
 std::unordered_map< const ColVariable * ,
		     std::optional< std::array< double , 2 > > > f_unfix;

/*--------------------------------------------------------------------------*/

 };  // end( class( MILPRelaxationSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif /* MILPRelaxationSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File MILPRelaxationSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
