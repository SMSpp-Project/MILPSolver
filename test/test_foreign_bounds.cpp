/*--------------------------------------------------------------------------*/
/*--------------------- File test_foreign_bounds.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a OneVarConstraint on a column of a :MILPSolver that is of a
 * Block the Solver does not load, i.e., an excluded sub-Block [see
 * Solver::set_excluded_blocks()] or the father of the Block, is ignored, as
 * a row of such a Block is: it is not a bound of the column, a change of it
 * changes nothing, and its dual is not written. The problem is
 *
 *     min  - x
 *     s.t. x >= 1
 *          0 <= x <= 10
 *
 * with the row, the box and the Objective in the Block of the Solver, and
 * the OneVarConstraint x <= 4 in the other Block, with dual 42: the optimum
 * is - 10 at x = 10, also after that OneVarConstraint is changed to x <= 3,
 * and its dual stays 42. First the Solver is attached to the father, with
 * the OneVarConstraint in its excluded sub-Block, then to the sub-Block,
 * with the OneVarConstraint in the father. Each time the status has to be
 * kOK with the optimality conditions checked at 1e-6 [see dblKKTTol], the
 * value and that of the column have to be the expected ones, up to 1e-6, and
 * the safe bound [see intSafeBound] has to be finite, not above the optimum
 * and within 1e-5 of it. The Solvers are those of LPPar-kkt.txt; one that is
 * not in the factory is skipped, and the test is skipped (exit status 77)
 * if none of them is.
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

/// the father and its sub-Block, the problem in one, the foreign bound in
/// the other
struct Problem {
 AbstractBlock * father;
 AbstractBlock * child;
 AbstractBlock * mine;    // the Block of the Solver
 ColVariable * x;
 BoxConstraint * other;   // the OneVarConstraint of the other Block
 };

/*--------------------------------------------------------------------------*/
/// the problem in the father (\p in_father) or in the child

static Problem make_problem( bool in_father )
{
 Problem pb;
 pb.father = new OwnBlock;
 pb.child = new OwnBlock( pb.father );
 pb.father->add_nested_Block( pb.child );
 pb.mine = in_father ? pb.father : pb.child;
 auto theirs = in_father ? pb.child : pb.father;

 auto & x = * new std::vector< ColVariable >( 1 );
 x[ 0 ].set_type( ColVariable::kNonNegative , eNoMod );
 pb.mine->add_static_variable( x , "x" );
 owned( pb.mine->get_static_variable_groups() , & x );
 pb.x = & x[ 0 ];

 auto & box = * new std::vector< BoxConstraint >( 1 );
 box[ 0 ].set_variable( pb.x , eNoMod );
 box[ 0 ].set_lhs( 0 , eNoMod );
 box[ 0 ].set_rhs( 10 , eNoMod );
 pb.mine->add_static_constraint( box , "box" );
 owned( pb.mine->get_static_constraint_groups() , & box );

 auto & row = * new std::vector< FRowConstraint >( 1 );
 row[ 0 ].set_function( new LinearFunction(
			    { std::make_pair( pb.x , 1.0 ) } ) , eNoMod );
 row[ 0 ].set_lhs( 1 , eNoMod );
 row[ 0 ].set_rhs( Inf< double >() , eNoMod );
 pb.mine->add_static_constraint( row , "row" );
 owned( pb.mine->get_static_constraint_groups() , & row );

 auto obj = new FRealObjective( pb.mine , new LinearFunction(
			    { std::make_pair( pb.x , -1.0 ) } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 pb.mine->set_objective( obj , eNoMod );

 auto & other = * new std::vector< BoxConstraint >( 1 );
 other[ 0 ].set_variable( pb.x , eNoMod );
 other[ 0 ].set_lhs( - Inf< double >() , eNoMod );
 other[ 0 ].set_rhs( 4 , eNoMod );
 other[ 0 ].set_dual( 42 );
 theirs->add_static_constraint( other , "other" );
 owned( theirs->get_static_constraint_groups() , & other );
 pb.other = & other[ 0 ];

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// solves with each Solver of \p pb.mine, checking the value, that of the
/// column, the safe bound and the dual of the foreign bound; returns the
/// number of failures

static int check( const std::string & what , const Problem & pb )
{
 int failures = 0;
 for( auto solver : pb.mine->get_registered_solvers() ) {
  auto s = static_cast< MILPSolver * >( solver );
  const auto st = s->compute();
  const double v = st == Solver::kOK ? s->get_var_value() : NAN;
  if( st == Solver::kOK ) {
   s->get_var_solution( nullptr );
   s->get_dual_solution( nullptr );
   }
  const double sb = s->get_safe_bound();
  const double d = pb.other->get_dual();
  const bool ok = ( st == Solver::kOK ) && ( std::abs( v + 10 ) <= 1e-6 ) &&
                  ( std::abs( pb.x->get_value() - 10 ) <= 1e-6 ) &&
                  std::isfinite( sb ) && ( sb <= - 10 + 1e-9 ) &&
                  ( std::abs( sb + 10 ) <= 1e-5 ) && ( d == 42 );
  std::cout << s->classname() << ", " << what << ": status " << st
	    << ", value " << v << ", column " << pb.x->get_value()
	    << ", safe bound " << sb << ", foreign dual " << d
	    << ( ok ? " -> OK" : " -> KO" ) << std::endl;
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

 // the Solver on the father, the bound in the excluded child
 {
  auto pb = make_problem( true );
  std::unordered_set< Block * > excluded = { pb.child };
  auto cfg = bsc->clone();
  cfg->apply( pb.father , & excluded );

  failures += check( "excluded x <= 4" , pb );
  pb.other->set_rhs( 3 );
  failures += check( "excluded x <= 3" , pb );

  cfg->clear();
  cfg->apply( pb.father );
  delete cfg;
  delete pb.father;
  }

 // the Solver on the child, the bound in the father
 {
  auto pb = make_problem( false );
  auto cfg = bsc->clone();
  cfg->apply( pb.child );

  failures += check( "father x <= 4" , pb );
  pb.other->set_rhs( 3 );
  failures += check( "father x <= 3" , pb );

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
/*-------------------- End File test_foreign_bounds.cpp --------------------*/
/*--------------------------------------------------------------------------*/
