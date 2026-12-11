/*--------------------------------------------------------------------------*/
/*----------------------- File MILPRelaxationSolver.h ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the MILPRelaxationSolver class, a RelaxationSolver [see
 * ChangeSolver.h] that gives a branch-and-bound driver such as
 * BranchAndXSolver the continuous relaxation of the Block at each node,
 * solved by any :MILPSolver chosen by its name, and branches upon the
 * integer variables that are fractional in its solution; and for the
 * Change of its children, the class MILPRelaxationChange.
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
/// the continuous relaxation of any :MILPSolver as a RelaxationSolver
/** The MILPRelaxationSolver is the RelaxationSolver [see ChangeSolver.h] of
 * a branch-and-bound driver such as BranchAndXSolver whose node is the
 * continuous relaxation of the Block, solved by an inner :MILPSolver that
 * the MILPRelaxationSolver owns: the Solver of name strInnerSolverName,
 * created by the Solver factory, given the ComputeConfig of the file
 * strInnerSolverCfg [see set_par()]. The inner Solver has to solve the
 * relaxation, i.e., its ComputeConfig has to set MILPSolver::intRelaxIntVars
 * to 1, which compute() checks; nothing else of it is set by the
 * MILPRelaxationSolver, which is thus agnostic of the back-end.
 *
 * The inner Solver is attached to the Block of the MILPRelaxationSolver, and
 * not registered to it: it has the Modification that the
 * MILPRelaxationSolver receives [see add_Modification()], as the
 * BranchAndXSolver forwards to its inner Solver those it receives. A
 * branching is an AbstractChange [see MILPRelaxationChange] that apply()
 * applies to the Block, i.e., a change of the BoxConstraint, LBConstraint or
 * UBConstraint of an integer variable (AbstractChange::eChgLB and eChgUB),
 * whose Modification reaches the inner Solver as any other change of a
 * bound, or the fixing of an integer variable whose type alone bounds it
 * within the two integers around its value, a binary one, say
 * (AbstractChange::eFixX). Hence an integer variable with no such type needs
 * a BoxConstraint (one with infinite sides will do), or an LBConstraint and
 * an UBConstraint, which apply() changes; each RelaxationSolver of the driver
 * applies the Change, so that with two of them on the same Block the bound is
 * written twice, which does no harm.
 *
 * compute() solves the relaxation of the node, giving the inner Solver the
 * cutoffs it is given (dblUpCutOff and dblLwCutOff, which the driver sets to
 * the incumbent) and dblMaxTime, and returns its status; the bound is that of
 * the inner Solver (get_lb() for a minimization, get_ub() for a
 * maximization), or its safe bound when it computes one [see
 * MILPSolver::intSafeBound], which does not depend on its tolerances, and
 * the cutoff itself when the inner Solver returns kCutOff with a weaker
 * bound, since it has proven the relaxation beyond the cutoff. The
 * primal solution is read by column [see MILPSolver::get_col_solution()],
 * with nothing written in the Block. If every integer variable is within
 * the MILPSolver::dblIntFeasTol of the inner Solver of an integer, the node
 * has a true solution [see has_true_var_solution()], the solution itself,
 * whose value is that of the relaxation, and branch() returns no Change;
 * otherwise branch() returns the two children of the candidate that
 * intBranchStrategy chooses among the fractional integer variables, the
 * most fractional first [see BranchingRule], the one whose side is nearer
 * to the value of the variable first: the "down" child, \f$ x_j \leq
 * \lfloor \hat{x}_j \rfloor \f$, and the "up" one, \f$ x_j \geq \lceil
 * \hat{x}_j \rceil \f$. With intBranchEstimate the estimates of the two
 * children are given by branch_estimates(), in the same order.
 *
 * The State of the MILPRelaxationSolver is that of the inner Solver [see
 * get_State()], e.g., the basis of the last solve of GRBMILPSolver or
 * CPXMILPSolver, or the working set of DAQPMILPSolver [see
 * MILPSolverState]: the driver gives it back to a node whose father is not
 * the node last evaluated [see BranchAndXSolver::intNodeState], while down
 * the tree the inner Solver starts from its own last solve. GRBMILPSolver
 * and CPXMILPSolver start a QP from a basis only with the simplex method,
 * which their ComputeConfig has to ask for (Method 1 and CPXPARAM_QPMethod 2,
 * the dual simplex), since their default method for a QP does not use it.
 * Strong branching
 * starts each child from the State of the node, and leaves the inner Solver
 * with it afterwards. In a parallel exploration each worker has its own
 * MILPRelaxationSolver on its copy of the Block, hence its own inner
 * Solver. */

class MILPRelaxationSolver : public Solver , public RelaxationSolver ,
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
  * MILPRelaxationSolver has in addition to these of Solver:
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
  *   of the children. */

 enum int_par_type_MRS {
  intBranchStrategy = intLastAlgPar ,  ///< how the variable is chosen
  intStrongCands ,                     ///< candidates of strong branching
  intBranchEstimate ,                  ///< the estimates of the children
  intLastMRSPar  ///< first allowed new int parameter for derived classes
  };

 /// public enum for the string algorithmic parameters
 /** Public enum describing the algorithmic parameters of string type that
  * MILPRelaxationSolver has in addition to these of Solver:
  *
  * - strInnerSolverName [""]: the classname of the inner :MILPSolver,
  *   which the Solver factory creates when the parameter is set; a name
  *   that is not that of a :MILPSolver makes set_par() throw;
  *
  * - strInnerSolverCfg [""]: the file of the ComputeConfig of the inner
  *   Solver, which it is given when the parameter is set, or when the inner
  *   Solver is created; it has to set MILPSolver::intRelaxIntVars to 1;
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
  * cost; the id of a candidate is its column in the inner Solver. */

 enum str_par_type_MRS {
  strInnerSolverName = strLastAlgPar ,  ///< classname of the inner Solver
  strInnerSolverCfg ,                   ///< its ComputeConfig
  strStrongLog ,                        ///< the file of the strong branching
  strBranchModel ,                      ///< the file of the model of eLearned
  strEstimateModel ,                    ///< the priors of the pseudocosts
  strLastMRSPar  ///< first allowed new string parameter for derived classes
  };

/** @} ---------------------------------------------------------------------*/
/*------------------- CONSTRUCTING AND DESTRUCTING -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing MILPRelaxationSolver
 * @{ */

 /// void constructor
 MILPRelaxationSolver( void ) : Solver() , RelaxationSolver() {}

 /// destructor: deletes the inner Solver
 ~MILPRelaxationSolver() override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods of Solver that are redefined
 * @{ */

 /// sets the Block, and that of the inner Solver
 void set_Block( Block * block ) override;

 /// forwards the Modification to the inner Solver, if any
 void add_Modification( sp_Mod & mod ) override;

 /// the Modification that the inner Solver reads, all of them if none
 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  return( f_inner ? f_inner->concerned_by()
		  : Modification::ModConcern( Modification::eModAnything ) );
  }

 /// solves the relaxation of the node [see the class comment]
 /** Throws std::logic_error if there is no inner Solver or no Block, and
  * std::invalid_argument if the inner Solver does not have
  * MILPSolver::intRelaxIntVars == 1. */

 int compute( bool changedvars = true ) override;

 /// the lower bound of the relaxation, as of the last compute()
 OFValue get_lb( void ) override { return( f_lb ); }

 /// the upper bound of the relaxation, as of the last compute()
 OFValue get_ub( void ) override { return( f_ub ); }

 /// the value of the solution of the relaxation
 OFValue get_var_value( void ) override { return( f_value ); }

 /// whether the last compute() has a solution of the relaxation
 [[nodiscard]] bool has_var_solution( void ) override {
  return( ! f_x.empty() );
  }

 /// writes the solution of the relaxation in the Block
 void get_var_solution( Configuration * solc = nullptr ) override;

 /// the iterations of the inner Solver in the last compute(), and in the
 /// strong branching that followed it
 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_iter );
  }

 /// the State of the inner Solver, nullptr if none [see MILPSolverState]
 [[nodiscard]] State * get_State( void ) const override {
  return( f_inner ? f_inner->get_State() : nullptr );
  }

 /// gives the State to the inner Solver, for its next solve
 void put_State( const State & state ) override {
  if( f_inner )
   f_inner->put_State( state );
  }

 /// gives the State to the inner Solver, for its next solve
 void put_State( State && state ) override {
  if( f_inner )
   f_inner->put_State( std::move( state ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters
 * @{ */

 using Solver::set_par;  // keep the other set_par() visible

 void set_par( idx_type par , int value ) override;

 /// besides setting it, gives dblMaxTime, dblUpCutOff and dblLwCutOff to
 /// the inner Solver
 void set_par( idx_type par , double value ) override;

 /// strInnerSolverName creates the inner Solver, strInnerSolverCfg gives it
 /// its ComputeConfig
 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( intLastMRSPar );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( strLastMRSPar );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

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

 /// applies the Change to the Block, and records a branching, if any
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

 /// true if every integer variable is integer in the solution
 [[nodiscard]] bool has_true_var_solution( void ) override {
  return( f_integral );
  }

 /// the value of the true solution for a maximization, - infinity if none
 [[nodiscard]] OFValue get_true_lb( void ) override {
  return( f_integral ? f_value : - Inf< OFValue >() );
  }

 /// the value of the true solution for a minimization, + infinity if none
 [[nodiscard]] OFValue get_true_ub( void ) override {
  return( f_integral ? f_value : Inf< OFValue >() );
  }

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

 /// makes v_int_col and v_int_var out of the columns of the inner Solver
 void sync_columns( void );

 /// the bounds of \p var in the node: those of its type, restricted by its
 /// BoxConstraint, LBConstraint, UBConstraint and fixing; \p con tells
 /// whether it has a Constraint of the lower and of the upper bound
 static std::array< double , 2 > node_bounds( const ColVariable & var ,
					      std::array< bool , 2 > & con );

 /// the fraction of the integer variables fixed in the node
 [[nodiscard]] double fixed_fraction( void ) const;

 /// the fractional integer columns, as BranchCandidate, the most
 /// fractional first
 [[nodiscard]] std::vector< BranchCandidate > candidates( void ) const;

 /// the two children of the candidate, the "down" one first
 [[nodiscard]] std::array< Change * , 2 > children(
				    const BranchCandidate & bc ) const;

 /// the bounds of the children of the candidates, for strong branching,
 /// each one solved from \p state, if any
 [[nodiscard]] BranchingRule::Evaluator evaluator(
				const std::vector< BranchCandidate > & cands ,
				const std::shared_ptr< const State > & state );

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED FIELDS -----------------------------*/
/*--------------------------------------------------------------------------*/

 MILPSolver * f_inner = nullptr;  ///< the inner Solver, owned
 std::string f_inner_name;        ///< strInnerSolverName
 std::string f_inner_cfg;         ///< strInnerSolverCfg

 /// the choice of the variable and the estimates of the children
 BranchingRule f_rule;

 double f_max_time = Inf< double >();         ///< dblMaxTime
 double f_up_cutoff = Inf< double >();        ///< dblUpCutOff
 double f_lw_cutoff = - Inf< double >();      ///< dblLwCutOff

 // the integer columns of the inner Solver

 /// the columns of the integer variables, in increasing order
 std::vector< int > v_int_col;

 /// the integer variables, by the positions in v_int_col
 std::vector< const ColVariable * > v_int_var;

 // what the last compute() has found

 int f_status = kError;                    ///< its status
 bool f_max = false;                       ///< whether it is a maximization
 OFValue f_lb = - Inf< OFValue >();        ///< the lower bound
 OFValue f_ub = Inf< OFValue >();          ///< the upper bound
 OFValue f_value = 0;                      ///< the value of the solution
 std::vector< double > f_x;                ///< the solution, by column
 bool f_integral = false;                  ///< whether it is a true one
 long f_iter = 0;                          ///< the inner iterations

 /// the branching of the Change applied last, whose child the next
 /// compute() solves [see MILPRelaxationChange]
 std::optional< MILPRelaxationChange::Branching > f_pending;

 /// the estimates of the children of the last branch()
 std::vector< double > f_estimates;

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE PART --------------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /// gives the inner Solver the ComputeConfig of strInnerSolverCfg
 void apply_inner_ComputeConfig( void );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( MILPRelaxationSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif /* MILPRelaxationSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File MILPRelaxationSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
