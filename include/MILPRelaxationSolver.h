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
 * MILPRelaxationSolver::intBranchEstimate]; the record is not serialized,
 * and its undo is a plain AbstractChange. */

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

 /// the branching the Change comes from, if recorded
 [[nodiscard]] const std::optional< Branching > & get_branching( void )
  const { return( f_branching ); }

 private:

 std::optional< Branching > f_branching;  ///< the branching, if any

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
 * binary one, say. If the back-end can write the bounds of a column in the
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
  *   fractional integer variable is rounded into a true solution [see
  *   round_solution()]: 0 does not, and 1 does. FASTQPARelaxationSolver,
  *   whose nodes have true solutions of their own, ignores it. */

 enum int_par_type_MRS {
  intBranchStrategy = intLastAlgParMILP ,  ///< how the variable is chosen
  intStrongCands ,                         ///< candidates of strong branching
  intBranchEstimate ,                      ///< the estimates of the children
  intRoundRelaxation ,                     ///< whether the solution is rounded
  intLastAlgParMRS  ///< first allowed new int parameter for derived classes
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
  * has_true_var_solution() and branch()]. */

 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters
 * @{ */

 using MILPSolver::set_par;  // keep the other set_par() visible
 using MILPSolver::get_int_par;
 using MILPSolver::get_str_par;

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( MILPSolver::get_num_int_par() + intLastAlgParMRS -
	  intLastAlgParMILP );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( MILPSolver::get_num_str_par() + strLastAlgParMRS -
	  strLastAlgParMILP );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type par )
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
 /// branching, if any [see the class comment]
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

 /// rounds the solution f_x of the relaxation into a true one, if it can
 /** Called only after a kOK solve, since a solve stopped early (kStopTime,
  * kStopIter, kLowPrecision, ...) leaves rows that are not those of the
  * relaxation unchecked. Each integer variable that is not integer in f_x
  * (within dblIntFeasTol or not) takes the integer nearest to its value
  * within its bounds in the node [see node_bounds()], the others keep
  * theirs. The point is a true solution, in f_round_x with its value in
  * f_round_value and f_rounded true, if each such variable has an integer
  * within its bounds, the value of the point is better than the cutoff
  * (dblUpCutOff for a minimization, dblLwCutOff for a maximization) and
  * not better than the bound of the node [see node_bound()], and each row
  * of the problem with a variable whose value changes, which has to be one
  * of a LinearFunction or of a DQuadFunction (a QuadFunction included),
  * has its activity \f$ a \f$ within its sides \f$ [ l , u ] \f$ up to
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

 void round_solution( void );

 /// the bound of the node: get_lb() for a minimization, get_ub() for a
 /// maximization
 [[nodiscard]] double node_bound( void ) {
  return( f_max ? get_ub() : get_lb() );
  }

 /// the bounds of \p var in the node: those of its type, restricted by its
 /// BoxConstraint, LBConstraint, UBConstraint, the bounds in the solver
 /// only and its fixing; \p con tells whether it has a Constraint of the
 /// lower and of the upper bound
 [[nodiscard]] std::array< double , 2 > node_bounds(
		   const ColVariable & var , std::array< bool , 2 > & con ) const;

 /// applies \p chg in the solver, if it can, or to the Block
 Change * apply_change( Change * chg , bool doUndo );

 /// applies \p chg to the bounds in the solver only, if it is a Change of
 /// the bounds of a column that the back-end can write there, giving its
 /// undo in \p undo if \p doUndo; false, with nothing done, otherwise
 bool apply_in_solver( Change * chg , bool doUndo , Change * & undo );

 /// the side of \p var that AbstractChange::apply() changes, the upper one
 /// if \p ub, i.e., that of its first BoxConstraint, or LBConstraint
 /// (UBConstraint); infinite if there is none
 static double change_side( const ColVariable & var , bool ub );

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

 // its rounding [see round_solution()]

 bool f_round = true;               ///< the value of intRoundRelaxation
 bool f_rounded = false;            ///< whether it is a true solution
 OFValue f_round_value = 0;         ///< its value
 std::vector< double > f_round_x;   ///< the point, by column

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
