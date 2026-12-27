/*--------------------------------------------------------------------------*/
/*---------------------- File test_objective_sum.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the cost of a column of a MILPSolver is the sum of its
 * coefficients in all the Objective it is in, also after the Modification
 * of one of them. A Block with the Variable x has two sub-Block, whose
 * Objective are 2 x and 3 x, so that the cost of x is 5; the MILPSolver of
 * the base class, which keeps the vectors of the problem and updates them
 * itself [see MILPSolver::get_objective()], has to give, after each of
 *
 * - the constant of the first Objective set to 1: 5;
 * - the coefficient of x in the first Objective set to 4: 7;
 * - x removed from the second Objective: 4;
 * - x added again to the second Objective with coefficient 1: 5.
 *
 * Before, a change of the constant wrote 2 (the coefficient of the first
 * Objective alone) and the removal left 7.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iostream>

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "MILPSolver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

int main( void )
{
 auto father = new OwnBlock;
 auto & x = * new std::vector< ColVariable >( 1 );
 x[ 0 ].set_type( ColVariable::kNonNegative , eNoMod );
 father->add_static_variable( x , "x" );
 owned( father->get_static_variable_groups() , & x );

 LinearFunction * lf[ 2 ];
 const double c[ 2 ] = { 2 , 3 };
 for( int k = 0 ; k < 2 ; ++k ) {
  auto sub = new OwnBlock( father );
  father->add_nested_Block( sub );
  lf[ k ] = new LinearFunction( { std::make_pair( & x[ 0 ] , c[ k ] ) } );
  auto obj = new FRealObjective( sub , lf[ k ] );
  obj->set_sense( Objective::eMin , eNoMod );
  sub->set_objective( obj , eNoMod );
  }

 auto s = static_cast< MILPSolver * >( Solver::new_Solver( "MILPSolver" ) );
 father->register_Solver( s );

 int failures = 0;
 auto check = [ & ]( const std::string & what , double cost ) {
  s->compute();
  const double v = s->get_objective()[ s->index_of_variable( & x[ 0 ] ) ];
  const bool ok = std::abs( v - cost ) <= 1e-12;
  std::cout << what << ": cost of x " << v << ( ok ? " -> OK" : " -> KO" )
	    << std::endl;
  if( ! ok )
   ++failures;
  };

 check( "loaded" , 5 );
 lf[ 0 ]->set_constant_term( 1 );
 check( "constant of the first set to 1" , 5 );
 lf[ 0 ]->modify_coefficient( 0 , 4 );
 check( "x in the first set to 4" , 7 );
 lf[ 1 ]->remove_variable( 0 );
 check( "x removed from the second" , 4 );
 lf[ 1 ]->add_variable( & x[ 0 ] , 1 );
 check( "x added to the second with 1" , 5 );

 father->unregister_Solver( s , true );
 delete father;

 std::cout << ( failures ? "Shit happened!!" : "All tests passed!!" )
	   << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_objective_sum.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
