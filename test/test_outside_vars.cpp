/*--------------------------------------------------------------------------*/
/*---------------------- File test_outside_vars.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a Variable in a row or in the Objective that is not a column
 * of a :MILPSolver enters the problem as a constant at its current value.
 * The problem is
 *
 *     min  x + 2 y
 *     s.t. x + y >= 5
 *          0 <= x <= 10
 *
 * with the row and the Objective in a Block whose sub-Block, holding y, is
 * excluded [see Solver::set_excluded_blocks()]: with y = 3 the optimum is 8
 * at x = 2, with y = 1 (changed with no Modification) it is 6 at x = 4, with
 * the row changed to x + y >= 6 it is 7 at x = 5, and with the row relaxed,
 * which x = 0 violates, it is 2 at x = 0. Then the :MILPSolver is attached
 * to the sub-Block, holding
 *
 *     min  y + 3 x
 *     s.t. y - x >= 1
 *          y >= 0
 *
 * with x of the father: with x = 2 the optimum is 9, with x = 4 it is 17.
 * Each time the status has to be kOK with the optimality conditions checked
 * at 1e-6 [see dblKKTTol], which a relaxed row does not enter, the value and
 * that of the column have to be the expected ones, up to 1e-6, and the safe
 * bound [see intSafeBound] has to be finite, not above the optimum and
 * within 1e-5 of it (the duals of DAQPMILPSolver leave it 5e-6 below). The
 * Solvers are those of LPPar-kkt.txt; one that is not in the factory is
 * skipped, and the test is skipped (exit status 77) if none of them is.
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
#include <iostream>
#include <unordered_set>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "OneVarConstraint.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

/// the father, with x, and its sub-Block, with y
struct Problem {
 AbstractBlock * father;
 AbstractBlock * child;
 ColVariable * x;
 ColVariable * y;
 FRowConstraint * row;  // the row of the Block the Solver is attached to
 };

/*--------------------------------------------------------------------------*/
/// the row and the Objective in the father (\p in_father) or in the child

static Problem make_problem( bool in_father )
{
 Problem pb;
 pb.father = new OwnBlock;
 pb.child = new OwnBlock( pb.father );
 pb.father->add_nested_Block( pb.child );

 auto & x = * new std::vector< ColVariable >( 1 );
 x[ 0 ].set_type( ColVariable::kNonNegative , eNoMod );
 pb.father->add_static_variable( x , "x" );
 owned( pb.father->get_static_variable_groups() , & x );
 pb.x = & x[ 0 ];

 auto & y = * new std::vector< ColVariable >( 1 );
 y[ 0 ].set_type( ColVariable::kNonNegative , eNoMod );
 pb.child->add_static_variable( y , "y" );
 owned( pb.child->get_static_variable_groups() , & y );
 pb.y = & y[ 0 ];

 auto & row = * new std::vector< FRowConstraint >( 1 );
 pb.row = & row[ 0 ];
 auto b = in_father ? pb.father : pb.child;
 if( in_father ) {
  auto & box = * new std::vector< BoxConstraint >( 1 );
  box[ 0 ].set_variable( pb.x , eNoMod );
  box[ 0 ].set_lhs( 0 , eNoMod );
  box[ 0 ].set_rhs( 10 , eNoMod );
  b->add_static_constraint( box , "box" );
  owned( b->get_static_constraint_groups() , & box );

  row[ 0 ].set_function( new LinearFunction(
			  { std::make_pair( pb.x , 1.0 ) ,
			    std::make_pair( pb.y , 1.0 ) } ) , eNoMod );
  row[ 0 ].set_lhs( 5 , eNoMod );
  }
 else {
  row[ 0 ].set_function( new LinearFunction(
			  { std::make_pair( pb.y , 1.0 ) ,
			    std::make_pair( pb.x , -1.0 ) } ) , eNoMod );
  row[ 0 ].set_lhs( 1 , eNoMod );
  }
 row[ 0 ].set_rhs( Inf< double >() , eNoMod );
 b->add_static_constraint( row , "row" );
 owned( b->get_static_constraint_groups() , & row );

 auto obj = new FRealObjective( b , new LinearFunction(
			  { std::make_pair( pb.x , in_father ? 1.0 : 3.0 ) ,
			    std::make_pair( pb.y , in_father ? 2.0 : 1.0 ) } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 b->set_objective( obj , eNoMod );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// solves with each Solver of \p b, checking the value, that of the column
/// \p col and the safe bound; returns the number of failures

static int check( const std::string & what , Block * b , ColVariable * col ,
		  double opt , double xopt )
{
 int failures = 0;
 for( auto solver : b->get_registered_solvers() ) {
  auto s = static_cast< MILPSolver * >( solver );
  const auto st = s->compute();
  const double v = st == Solver::kOK ? s->get_var_value() : NAN;
  if( st == Solver::kOK )
   s->get_var_solution( nullptr );
  const double sb = s->get_safe_bound();
  const bool ok = ( st == Solver::kOK ) && ( std::abs( v - opt ) <= 1e-6 ) &&
                  ( std::abs( col->get_value() - xopt ) <= 1e-6 ) &&
                  std::isfinite( sb ) && ( sb <= opt + 1e-9 ) &&
                  ( std::abs( sb - opt ) <= 1e-5 );
  std::cout << s->classname() << ", " << what << ": status " << st
	    << ", value " << v << ", column " << col->get_value()
	    << ", safe bound " << sb << ( ok ? " -> OK" : " -> KO" )
	    << std::endl;
  if( ! ok )
   ++failures;
  }
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "LPPar-kkt.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
					   Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

 int failures = 0;

 // the Solver on the father, the child excluded
 {
  auto pb = make_problem( true );
  std::unordered_set< Block * > excluded = { pb.child };
  pb.y->set_value( 3 );
  auto cfg = bsc->clone();
  cfg->apply( pb.father , & excluded );

  failures += check( "y = 3" , pb.father , pb.x , 8 , 2 );
  pb.y->set_value( 1 );
  failures += check( "y = 1" , pb.father , pb.x , 6 , 4 );
  pb.row->set_lhs( 6 );
  failures += check( "x + y >= 6" , pb.father , pb.x , 7 , 5 );
  pb.row->relax( true );
  failures += check( "row relaxed" , pb.father , pb.x , 2 , 0 );

  cfg->clear();
  cfg->apply( pb.father );
  delete cfg;
  delete pb.father;
  }

 // the Solver on the child, x being of the father
 {
  auto pb = make_problem( false );
  pb.x->set_value( 2 );
  auto cfg = bsc->clone();
  cfg->apply( pb.child );

  failures += check( "x = 2" , pb.child , pb.y , 9 , 3 );
  pb.x->set_value( 4 );
  failures += check( "x = 4" , pb.child , pb.y , 17 , 5 );

  cfg->clear();
  cfg->apply( pb.child );
  delete cfg;
  delete pb.father;
  }

 delete bsc;

 std::cout << ( failures ? "Shit happened!!" : "All tests passed!!" )
	   << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_outside_vars.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
