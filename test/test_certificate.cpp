/*--------------------------------------------------------------------------*/
/*----------------------- File test_certificate.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that GRBMILPSolver, which solves an infeasible problem again to
 * give its certificate [see GRBMILPSolver::compute_certificate()], runs
 * that solve when the certificate is asked for and not in compute() [see
 * GRBMILPSolver::ensure_certificate()]. The program is the infeasible one
 * of test_farkas,
 *
 *     min  x + y  s.t.  2x + y >= 3 ,  x + 2y >= 3 ,  x + y <= 7/5 ,
 *                       x , y >= 0
 *
 * which the GRBMILPSolver of LPPar-certificate.txt has to find kInfeasible;
 * then the first has_dual_direction() has to answer true after a solve,
 * i.e., with the seconds of MILPSolver::ePhaseSolve grown, and the second
 * one and get_dual_direction() with no solve, the certificate being there.
 * If GRBMILPSolver is not in the build the test exits with 77, the status
 * ctest reads as "skipped" [see test_common.h].
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <iostream>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
// the infeasible program

static AbstractBlock * build( void )
{
 auto ab = new OwnBlock();

 auto x = new std::vector< ColVariable >( 2 );
 for( auto & v : *x )
  v.is_positive( true );
 ab->add_static_variable( *x , "x" );
 owned( ab->get_static_variable_groups() , x );

 auto rows = new std::vector< FRowConstraint >( 3 );
 const double a[ 3 ][ 2 ] = { { 2 , 1 } , { 1 , 2 } , { 1 , 1 } };
 for( int i = 0 ; i < 3 ; ++i ) {
  (*rows)[ i ].set_function( new LinearFunction( {
		  std::make_pair( &(*x)[ 0 ] , a[ i ][ 0 ] ) ,
		  std::make_pair( &(*x)[ 1 ] , a[ i ][ 1 ] ) } ) );
  (*rows)[ i ].set_lhs( i < 2 ? 3 : - Inf< double >() );
  (*rows)[ i ].set_rhs( i < 2 ? Inf< double >() : 1.4 );
  }
 ab->add_static_constraint( *rows , "rows" );
 owned( ab->get_static_constraint_groups() , rows );

 ab->set_objective( new FRealObjective( ab , new LinearFunction( {
			   std::make_pair( &(*x)[ 0 ] , 1.0 ) ,
			   std::make_pair( &(*x)[ 1 ] , 1.0 ) } ) ) );
 return( ab );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "LPPar-certificate.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
					   Configuration::deserialize( fn ) );
 keep_available_Solvers( bsc , fn );

 auto block = build();
 bsc->apply( block );
 bsc->clear();  // the clear()-ed BlockSolverConfig is for the cleanup

 int failures = 0;
 for( auto slv : block->get_registered_solvers() ) {
  auto s = dynamic_cast< MILPSolver * >( slv );
  const int st = s->compute();
  const double t0 = s->get_phase_time( MILPSolver::ePhaseSolve );
  const bool has = s->has_dual_direction();
  const double t1 = s->get_phase_time( MILPSolver::ePhaseSolve );
  const bool again = s->has_dual_direction();
  if( again )
   s->get_dual_direction();
  const double t2 = s->get_phase_time( MILPSolver::ePhaseSolve );
  const bool ok = ( st == Solver::kInfeasible ) && has && again &&
                  ( t1 > t0 ) && ( t2 == t1 );
  std::cout << slv->classname() << ": status " << st << ", certificate "
            << ( has ? "" : "none " ) << "after a solve of " << t1 - t0
            << " s, then " << t2 - t1 << " s" << ( ok ? "" : "  <-- FAILED" )
            << std::endl;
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
/*--------------------- End File test_certificate.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
