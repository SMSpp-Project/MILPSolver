/*--------------------------------------------------------------------------*/
/*------------------------ File test_pump_time.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the feasibility pump of a MILPRelaxationSolver [see
 * MILPRelaxationSolver::pump()] is within the dblMaxTime of compute(), as
 * the solves of MILPSolver::compute() are [see MILPSolver::time_left()].
 * The MIP is min - x - 0.9 z , x + z = 1.5 , x , z in { 0 , 1 }, whose
 * relaxation has x = 1 , z = 0.5 and value - 1.45, and which has no integer
 * solution: the pump of LPCfg-round-pump-time.txt, with 10^9 iterations,
 * would run for ever, were it not for dblMaxTime, which is 1 second. Each
 * Solver of MILPPar-pump-time.txt that is in the factory has to end
 * compute() kOK, with the bound of the relaxation, which it solves again
 * after the pump, with no true solution, and within 3 seconds, the 2 beyond
 * dblMaxTime being for a loaded machine. The test is skipped (exit status
 * 77) if no Solver is in the factory.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPRelaxationSolver.h"

#include "OneVarConstraint.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
// the MIP, with x and z its two variables

static AbstractBlock * make( void )
{
 auto b = new OwnBlock;
 auto & x = * new std::vector< ColVariable >( 2 );
 auto & box = * new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  x[ i ].set_type( ColVariable::kInteger , eNoMod );
  box[ i ].set_variable( & x[ i ] );
  box[ i ].set_lhs( 0 );
  box[ i ].set_rhs( 1 );
  }
 b->add_static_variable( x , "v" );
 owned( b->get_static_variable_groups() , & x );
 b->add_static_constraint( box , "box" );
 owned( b->get_static_constraint_groups() , & box );

 auto & row = * new std::vector< FRowConstraint >( 1 );
 row[ 0 ].set_function( new LinearFunction( LinearFunction::v_coeff_pair{
				    { & x[ 0 ] , 1 } , { & x[ 1 ] , 1 } } ) );
 row[ 0 ].set_both( 1.5 );
 b->add_static_constraint( row , "row" );
 owned( b->get_static_constraint_groups() , & row );

 b->set_objective( new FRealObjective( b , new LinearFunction(
			  LinearFunction::v_coeff_pair{ { & x[ 0 ] , -1 } ,
							{ & x[ 1 ] , -0.9 } } ) ) ,
		   eNoMod );
 return( b );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 std::cout.precision( 12 );
 const std::string fn = "MILPPar-pump-time.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
					   Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

 auto block = make();
 bsc->apply( block );
 bsc->clear();  // the clear()-ed BlockSolverConfig is for the cleanup

 int failures = 0;
 for( auto slv : block->get_registered_solvers() ) {
  auto s = dynamic_cast< MILPRelaxationSolver * >( slv );
  if( ! s ) {
   std::cerr << "Error: " << slv->classname() << " is not a "
             << "MILPRelaxationSolver" << std::endl;
   return( 1 );
   }

  const auto start = std::chrono::steady_clock::now();
  const int st = s->compute();
  const std::chrono::duration< double > el =
   std::chrono::steady_clock::now() - start;

  bool ok = ( st == Solver::kOK ) && ( el.count() <= 3 );
  std::cout << slv->classname() << ": status " << st << " in "
            << el.count() << " s";
  if( st == Solver::kOK ) {
   const double bound = s->get_lb();
   std::cout << ", relaxation " << bound << ( s->has_true_var_solution() ?
					       ", true solution" : "" );
   ok = ok && ( std::abs( bound + 1.45 ) <= 1e-6 ) &&
        ( ! s->has_true_var_solution() );
   }
  std::cout << ( ok ? "" : "  <-- FAILED" ) << std::endl;
  if( ! ok )
   ++failures;
  }

 bsc->apply( block );
 delete bsc;
 delete block;

 if( failures ) {
  std::cout << failures << " failures" << std::endl;
  return( 1 );
  }
 std::cout << "all OK" << std::endl;
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_pump_time.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
