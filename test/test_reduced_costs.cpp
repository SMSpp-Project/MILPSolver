/*--------------------------------------------------------------------------*/
/*---------------------- File test_reduced_costs.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Main for testing that a :MILPSolver gives the reduced costs to the bounds
 * of the right column when the model has dynamic columns
 *
 * A :MILPSolver builds first the columns of all the static Variable, Block by
 * Block in breadth-first order, and then those of the dynamic ones, in the
 * order they arrive; the reduced cost of a column becomes the dual of the
 * OneVarConstraint bounding its Variable. The program is written so that a
 * dynamic Variable belongs to a Block that comes before the one of the static
 * Variable: the root Block has the dynamic y, and its only sub-Block has the
 * static x0 and x1, so that the columns are ( x0 , x1 , y ) while walking the
 * Variable of each Block in turn gives ( y , x0 , x1 ). The program is
 *
 *     min  3 y - x0 - 2 x1  s.t.  x0 + x1 <= 1.5 ,
 *                                 0 <= x0 <= 1 ,  0 <= x1 <= 1 ,  y >= 1
 *
 * the row and the bounds of x0 and x1 in the sub-Block, the bound of y in the
 * root Block, with the objective split in the same way. Its optimum is 0.5,
 * at ( x0 , x1 , y ) = ( 0.5 , 1 , 1 ): the dual of the row is 1, the reduced
 * costs are 0 for x0, which is strictly inside its bounds, -1 for x1 and 3 for
 * y, and these are what the duals of the three bounds must be (up to the sign
 * convention of MILPSolver::write_dual_solution(), which is why their absolute
 * value is compared).
 *
 * A second program checks which bound the reduced cost goes to when a column
 * has two one-sided bounds, the LBConstraint x >= 0 and the UBConstraint
 * x <= 1: with min x the optimum is x = 0, the reduced cost is 1 and it goes
 * to the lower bound, with min -x the optimum is x = 1, the reduced cost is
 * -1 and it goes to the upper one, the other bound getting 0 each time; the
 * dual is minus the reduced cost, so -1 and 1 respectively. The same program
 * is also solved as a maximization, max -x and max x, whose optima x = 0 and
 * x = 1 have the reduced costs -1 and 1: the reduced cost at a lower bound
 * being <= 0 in a maximization, they go to the lower and to the upper bound
 * respectively, again as the duals 1 and -1, which is the sign convention
 * of RowConstraint for a maximization.
 *
 * Every registered :MILPSolver among CPXMILPSolver, GRBMILPSolver,
 * HiGHSMILPSolver, DAQPMILPSolver, QPOASESMILPSolver, ClarabelMILPSolver,
 * ProxQPMILPSolver, PIQPMILPSolver, OSQPMILPSolver, HPIPMMILPSolver and
 * PDHCGMILPSolver solves the program, and the optimal value and the duals
 * are checked; a new one of each has also to have
 * intThrowReducedCostException at the value that get_dflt_int_par() gives.
 * SCIPMILPSolver is left out because it gives the duals only when
 * intComputeDuals is set, its presolve otherwise solving this program
 * without an LP; the reduced costs are handed to the bounds by
 * MILPSolver::write_dual_solution(), which is the same for all of them.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iostream>
#include <list>
#include <memory>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "OneVarConstraint.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the :MILPSolver to try, each skipped if it is not in the Solver factory

static const std::vector< std::string > SolverNames =
 { "CPXMILPSolver" , "GRBMILPSolver" , "MOSEKMILPSolver" , "HiGHSMILPSolver" ,
   "DAQPMILPSolver" , "QPOASESMILPSolver" , "ClarabelMILPSolver" ,
   "ProxQPMILPSolver" , "PIQPMILPSolver" , "OSQPMILPSolver" ,
   "HPIPMMILPSolver" , "PDHCGMILPSolver" };

/// the tolerance of every comparison

static constexpr double Eps = 1e-7;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// solves the program of the file comment with the given Solver
/** Returns true if the optimal value and the duals are right, printing what
 * is wrong otherwise. */

static bool solve( const std::string & solver_name )
{
 auto ab = new OwnBlock();
 auto sb = new OwnBlock( ab );

 // the root Block: the dynamic y, its bound and its part of the objective
 auto y = new std::list< ColVariable >( 1 );
 ab->add_dynamic_variable( *y , "y" );
 owned( ab->get_dynamic_variable_groups() , y );
 auto & yv = y->front();

 auto yb = new std::vector< BoxConstraint >( 1 );
 (*yb)[ 0 ].set_variable( & yv , eNoMod );
 (*yb)[ 0 ].set_lhs( 1 , eNoMod );
 (*yb)[ 0 ].set_rhs( Inf< double >() , eNoMod );
 ab->add_static_constraint( *yb , "y_bound" );
 owned( ab->get_static_constraint_groups() , yb );

 auto aobj = new FRealObjective( ab , new LinearFunction(
                                          { std::make_pair( & yv , 3.0 ) } ) );
 aobj->set_sense( Objective::eMin , eNoMod );
 ab->set_objective( aobj , eNoMod );

 // the sub-Block: the static x0 and x1, their bounds, the row and their
 // part of the objective
 auto x = new std::vector< ColVariable >( 2 );
 sb->add_static_variable( *x , "x" );
 owned( sb->get_static_variable_groups() , x );

 auto xb = new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  (*xb)[ i ].set_variable( & (*x)[ i ] , eNoMod );
  (*xb)[ i ].set_lhs( 0 , eNoMod );
  (*xb)[ i ].set_rhs( 1 , eNoMod );
  }
 sb->add_static_constraint( *xb , "x_bound" );
 owned( sb->get_static_constraint_groups() , xb );

 auto r = new std::vector< FRowConstraint >( 1 );
 (*r)[ 0 ].set_function( new LinearFunction(
  { std::make_pair( & (*x)[ 0 ] , 1.0 ) ,
    std::make_pair( & (*x)[ 1 ] , 1.0 ) } ) , eNoMod );
 (*r)[ 0 ].set_lhs( -Inf< double >() , eNoMod );
 (*r)[ 0 ].set_rhs( 1.5 , eNoMod );
 sb->add_static_constraint( *r , "r" );
 owned( sb->get_static_constraint_groups() , r );

 auto sobj = new FRealObjective( sb , new LinearFunction(
  { std::make_pair( & (*x)[ 0 ] , -1.0 ) ,
    std::make_pair( & (*x)[ 1 ] , -2.0 ) } ) );
 sobj->set_sense( Objective::eMin , eNoMod );
 sb->set_objective( sobj , eNoMod );

 ab->add_nested_Block( sb );

 auto bsc = new BlockSolverConfig( 1 );
 bsc->add_ComputeConfig( std::string( solver_name ) , nullptr );
 bsc->apply( ab );
 auto solver = static_cast< CDASolver * >(
                                    ab->get_registered_solvers().front() );
 solver->set_par( MILPSolver::intLogVerb , 0 );

 const auto status = solver->compute( false );
 bool ok = true;

 std::cout << solver_name << ": ";
 if( status != Solver::kOK ) {
  std::cout << "status " << status << " -> Error" << std::endl;
  ok = false;
  }
 else {
  solver->get_var_solution();
  solver->get_dual_solution();

  if( std::abs( solver->get_var_value() - 0.5 ) > Eps ) {
   std::cout << "value " << solver->get_var_value() << " != 0.5 ";
   ok = false;
   }

  auto check = [ & ok ]( const char * name , double dual , double right ) {
   if( std::abs( std::abs( dual ) - right ) > Eps ) {
    std::cout << "dual of " << name << " " << dual << " != " << right << " ";
    ok = false;
    }
   };

  check( "the row" , (*r)[ 0 ].get_dual() , 1 );
  check( "the bound of x0" , (*xb)[ 0 ].get_dual() , 0 );
  check( "the bound of x1" , (*xb)[ 1 ].get_dual() , 1 );
  check( "the bound of y" , (*yb)[ 0 ].get_dual() , 3 );

  std::cout << ( ok ? "-> OK" : "-> Error" ) << std::endl;
  }

 bsc->clear();
 bsc->apply( ab );
 delete bsc;
 delete ab;

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// solves min (or max) c x s.t. x >= 0 , x <= 1, with two one-sided bounds
/** Returns true if the reduced cost is on the bound the optimum is at. */

static bool solve_one_sided( const std::string & solver_name , double c ,
                             bool max )
{
 auto ab = new OwnBlock();

 auto x = new std::vector< ColVariable >( 1 );
 ab->add_static_variable( *x , "x" );
 owned( ab->get_static_variable_groups() , x );

 auto lb = new std::vector< LBConstraint >( 1 );
 (*lb)[ 0 ].set_variable( & (*x)[ 0 ] , eNoMod );
 (*lb)[ 0 ].set_lhs( 0 , eNoMod );
 ab->add_static_constraint( *lb , "x_lb" );
 owned( ab->get_static_constraint_groups() , lb );

 auto ub = new std::vector< UBConstraint >( 1 );
 (*ub)[ 0 ].set_variable( & (*x)[ 0 ] , eNoMod );
 (*ub)[ 0 ].set_rhs( 1 , eNoMod );
 ab->add_static_constraint( *ub , "x_ub" );
 owned( ab->get_static_constraint_groups() , ub );

 auto obj = new FRealObjective( ab , new LinearFunction(
                                    { std::make_pair( & (*x)[ 0 ] , c ) } ) );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 ab->set_objective( obj , eNoMod );

 auto bsc = new BlockSolverConfig( 1 );
 bsc->add_ComputeConfig( std::string( solver_name ) , nullptr );
 bsc->apply( ab );
 auto solver = static_cast< CDASolver * >(
                                    ab->get_registered_solvers().front() );
 solver->set_par( MILPSolver::intLogVerb , 0 );

 const auto status = solver->compute( false );
 bool ok = true;

 std::cout << solver_name << ( max ? " max " : " min " ) << c << " x: ";
 if( status != Solver::kOK ) {
  std::cout << "status " << status << " -> Error" << std::endl;
  ok = false;
  }
 else {
  solver->get_var_solution();
  solver->get_dual_solution();

  // the reduced cost is c, the dual of the bound the optimum is at - c, the
  // lower one if c > 0 in a minimization or c < 0 in a maximization; DAQP
  // gives it to about 1e-6, hence the looser tolerance
  const bool at_lb = max ? ( c < 0 ) : ( c > 0 );
  const double lb_dual = at_lb ? - c : 0;
  const double ub_dual = at_lb ? 0 : - c;
  const double tol = 1e-5;
  if( std::abs( (*lb)[ 0 ].get_dual() - lb_dual ) > tol ) {
   std::cout << "dual of the lower bound " << (*lb)[ 0 ].get_dual()
             << " != " << lb_dual << " ";
   ok = false;
   }
  if( std::abs( (*ub)[ 0 ].get_dual() - ub_dual ) > tol ) {
   std::cout << "dual of the upper bound " << (*ub)[ 0 ].get_dual()
             << " != " << ub_dual << " ";
   ok = false;
   }

  std::cout << ( ok ? "-> OK" : "-> Error" ) << std::endl;
  }

 bsc->clear();
 bsc->apply( ab );
 delete bsc;
 delete ab;

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 bool all_passed = true;
 bool any_solver = false;

 for( const auto & name : SolverNames ) {
  // skip the :MILPSolver that are not in the build
  if( ! Solver::has_Solver( name ) )
   continue;
  any_solver = true;

  if( ! solve( name ) )
   all_passed = false;

  // a new Solver has the value of intThrowReducedCostException that
  // get_dflt_int_par() gives, which a ComputeConfig with f_diff == 0 sets
  {
   std::unique_ptr< Solver > s( Solver::new_Solver( name ) );
   const auto p = s->int_par_str2idx( "intThrowReducedCostException" );
   if( s->get_int_par( p ) != s->get_dflt_int_par( p ) ) {
    std::cout << name << ": intThrowReducedCostException is "
	      << s->get_int_par( p ) << ", its default "
	      << s->get_dflt_int_par( p ) << " -> KO" << std::endl;
    all_passed = false;
    }
   }

  for( const bool max : { false , true } )
   for( const double c : { 1.0 , -1.0 } )
    if( ! solve_one_sided( name , c , max ) )
     all_passed = false;
  }

 if( ! any_solver ) {
  std::cout << "no :MILPSolver in this build, nothing to check" << std::endl;
  return( 0 );
  }

 if( all_passed )
  std::cout << "All tests passed!!" << std::endl;
 else
  std::cout << "Shit happened!!" << std::endl;

 return( all_passed ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_reduced_costs.cpp -------------------*/
/*--------------------------------------------------------------------------*/
