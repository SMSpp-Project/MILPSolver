/*--------------------------------------------------------------------------*/
/*-------------------- File test_shared_objective.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a :MILPSolver sums the coefficients of a ColVariable that is
 * in the Objective of two Block when one of them changes: x is a
 * ColVariable of a sub-Block, whose Objective is the DQuadFunction
 * x^2 - 4 x, and the Objective of the father is the DQuadFunction
 * x^2 - 2 x + y^2 - 2 y, with -10 <= x , y <= 10, so that the problem is
 *
 *     min  2 x^2 - 6 x + y^2 - 2 y
 *
 * whose optimum is -5.5. In the Objective of the father the linear and the
 * quadratic coefficient of x are then changed together (to -2 and 3, the
 * optimum being -3.25), the linear one alone (to -10, -13.25), x is
 * removed (-5) and given back with -2 and 1 (-5.5), then changed, removed
 * and given back again with no solve in between (-5.5, the Modification
 * being processed in a row), changed and removed with no solve in between
 * (-5) and given back once more (-5.5), and after each change the same
 * Solver has to find the optimum up to 1e-6 (relative to 1 + |optimum|).
 * The Solvers are those of QPPar-shared.txt; one that is
 * not in the factory is skipped, and the test is skipped (exit status 77)
 * if none of them is in the factory.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <tuple>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "OneVarConstraint.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/// the father, with the variable x of its sub-Block and the DQuadFunction
/// of its own Objective

struct Problem {
 AbstractBlock * father;
 ColVariable * x;
 DQuadFunction * f;
 };

/*--------------------------------------------------------------------------*/

static Problem make_problem( void )
{
 Problem pb;
 pb.father = new OwnBlock;
 auto son = new OwnBlock( pb.father );

 auto & x = * new std::vector< ColVariable >( 1 );
 son->add_static_variable( x , "x" );
 owned( son->get_static_variable_groups() , & x );
 auto & xb = * new std::vector< BoxConstraint >( 1 );
 xb[ 0 ].set_variable( & x[ 0 ] , eNoMod );
 xb[ 0 ].set_lhs( -10 , eNoMod );
 xb[ 0 ].set_rhs( 10 , eNoMod );
 son->add_static_constraint( xb , "x_bound" );
 owned( son->get_static_constraint_groups() , & xb );
 auto so = new FRealObjective( son , new DQuadFunction(
		   DQuadFunction::v_coeff_triple{ { & x[ 0 ] , -4 , 1 } } ) );
 so->set_sense( Objective::eMin , eNoMod );
 son->set_objective( so , eNoMod );

 auto & y = * new std::vector< ColVariable >( 1 );
 pb.father->add_static_variable( y , "y" );
 owned( pb.father->get_static_variable_groups() , & y );
 auto & yb = * new std::vector< BoxConstraint >( 1 );
 yb[ 0 ].set_variable( & y[ 0 ] , eNoMod );
 yb[ 0 ].set_lhs( -10 , eNoMod );
 yb[ 0 ].set_rhs( 10 , eNoMod );
 pb.father->add_static_constraint( yb , "y_bound" );
 owned( pb.father->get_static_constraint_groups() , & yb );
 pb.f = new DQuadFunction( DQuadFunction::v_coeff_triple{
			   { & x[ 0 ] , -2 , 1 } , { & y[ 0 ] , -2 , 1 } } );
 auto fo = new FRealObjective( pb.father , pb.f );
 fo->set_sense( Objective::eMin , eNoMod );
 pb.father->set_objective( fo , eNoMod );

 pb.father->add_nested_Block( son );
 pb.x = & x[ 0 ];
 return( pb );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "QPPar-shared.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
					   Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

 auto pb = make_problem();
 bsc->apply( pb.father );
 bsc->clear();  // the clear()-ed BlockSolverConfig is for the cleanup

 // the change, its description and the optimum after it; the first one
 // changes nothing
 const std::vector< std::tuple< std::string , std::function< void() > ,
				double > > steps = {
  { "first solve" , [](){} , -5.5 } ,
  { "x: -2 x + 3 x^2 in the father" , [ & ]() {
    pb.f->modify_term( pb.f->is_active( pb.x ) , -2 , 3 );
    } , -3.25 } ,
  { "x: -10 x in the father" , [ & ]() {
    pb.f->modify_linear_coefficient( pb.f->is_active( pb.x ) , -10 );
    } , -13.25 } ,
  { "x out of the father" , [ & ]() {
    pb.f->remove_variable( pb.f->is_active( pb.x ) );
    } , -5 } ,
  { "x back in the father" , [ & ]() {
    pb.f->add_variable( pb.x , -2 , 1 );
    } , -5.5 } ,
  { "x changed, out and back in the father, in one go" , [ & ]() {
    pb.f->modify_term( pb.f->is_active( pb.x ) , -6 , 2 );
    pb.f->remove_variable( pb.f->is_active( pb.x ) );
    pb.f->add_variable( pb.x , -2 , 1 );
    } , -5.5 } ,
  { "x changed and out of the father, in one go" , [ & ]() {
    pb.f->modify_term( pb.f->is_active( pb.x ) , -6 , 2 );
    pb.f->remove_variable( pb.f->is_active( pb.x ) );
    } , -5 } ,
  { "x back in the father once more" , [ & ]() {
    pb.f->add_variable( pb.x , -2 , 1 );
    } , -5.5 } };

 int failures = 0;
 for( const auto & [ what , change , opt ] : steps ) {
  change();
  for( auto s : pb.father->get_registered_solvers() ) {
   const auto st = s->compute();
   const double v = ( st == Solver::kOK ) ? s->get_var_value()
					  : std::nan( "" );
   const bool ok = std::abs( v - opt ) <= 1e-6 * ( 1 + std::abs( opt ) );
   std::cout << s->classname() << ", " << what << ": " << v
	     << " (status " << st << "), expected " << opt
	     << ( ok ? " -> OK" : " -> KO" ) << std::endl;
   if( ! ok )
    ++failures;
   }
  }

 bsc->apply( pb.father );
 delete bsc;
 delete pb.father;

 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------ End File test_shared_objective.cpp --------------------*/
/*--------------------------------------------------------------------------*/
