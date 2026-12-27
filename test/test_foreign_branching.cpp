/*--------------------------------------------------------------------------*/
/*-------------------- File test_foreign_branching.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the branching of a MILPRelaxationSolver reads the bounds of
 * the problem only, as MILPSolver::get_problem_bounds() does: a
 * OneVarConstraint on a column that is of a Block the Solver does not load
 * (the father of the Block, or an excluded sub-Block [see
 * Solver::set_excluded_blocks()]), or that is relaxed, is not a bound of the
 * column. The problems, with x a natural number (ColVariable::kNatural), are
 *
 * - "undo": max x , x <= 6.5 , 0 <= x <= 10 (a BoxConstraint), whose
 *   relaxation has x = 6.5, with the BoxConstraint x <= 4 as the other
 *   OneVarConstraint, before the first one among the active stuff of x:
 *   the "down" child x <= 6 has value 6, and its undo has to bring back
 *   the relaxation of the root, of value 6.5, the side of the undo being
 *   that of the BoxConstraint of the problem, not 4;
 *
 * - "fixing": max x , x <= 2.5, whose relaxation has x = 2.5, with the
 *   LBConstraint x >= 2 as the other OneVarConstraint: the "down" child has
 *   to be the change of the upper bound to 2 (AbstractChange::eChgUB),
 *   which the back-end writes in the solver only, not the fixing of x to 2
 *   (AbstractChange::eFixX), since the lower bound of x is 0, and the "up"
 *   one the change of the lower bound to 3 (AbstractChange::eChgLB).
 *
 * Each problem is solved three times: with the Solver on a sub-Block and the
 * other OneVarConstraint in the father, with the Solver on the father and
 * the other OneVarConstraint in its excluded sub-Block, and with the other
 * OneVarConstraint in the Block of the Solver, relaxed. Each solve has to
 * end kOK with the value said above, up to 1e-6. The Solvers are those of
 * LPPar-branch.txt, the back-ends that write the bounds of a column in the
 * solver only [see MILPSolver::write_col_bounds()]; one that is not in the
 * factory is skipped, and the test is skipped (exit status 77) if none of
 * them is.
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
#include <utility>

#include "AbstractBlock.h"

#include "AbstractChange.h"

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

/// where the other OneVarConstraint is
enum Where { kFather , kExcluded , kRelaxed };

/// the father and its sub-Block, the problem in one, the other
/// OneVarConstraint in the other or, relaxed, in the same
struct Problem {
 AbstractBlock * father;
 AbstractBlock * child;
 AbstractBlock * mine;    // the Block of the Solver
 ColVariable * x;
 };

/*--------------------------------------------------------------------------*/
/// the problem "undo" (\p undo) or "fixing", with the other
/// OneVarConstraint \p where

static Problem make_problem( bool undo , Where where )
{
 Problem pb;
 pb.father = new OwnBlock;
 pb.child = new OwnBlock( pb.father );
 pb.father->add_nested_Block( pb.child );
 pb.mine = ( where == kExcluded ) ? pb.father : pb.child;
 auto theirs = ( where == kRelaxed ) ? pb.mine :
               ( where == kExcluded ) ? pb.child : pb.father;

 auto & x = * new std::vector< ColVariable >( 1 );
 x[ 0 ].set_type( ColVariable::kNatural , eNoMod );
 pb.mine->add_static_variable( x , "x" );
 owned( pb.mine->get_static_variable_groups() , & x );
 pb.x = & x[ 0 ];

 // the other OneVarConstraint, first among the active stuff of x, which
 // is sorted by address [see ColVariable::add_active()]
 if( undo ) {
  auto first = new std::vector< BoxConstraint >( 1 );
  auto second = new std::vector< BoxConstraint >( 1 );
  if( & ( *second )[ 0 ] < & ( *first )[ 0 ] )
   std::swap( first , second );

  auto & other = *first;
  other[ 0 ].set_variable( pb.x , eNoMod );
  other[ 0 ].set_lhs( - Inf< double >() , eNoMod );
  other[ 0 ].set_rhs( 4 , eNoMod );
  theirs->add_static_constraint( other , "other" );
  owned( theirs->get_static_constraint_groups() , & other );
  if( where == kRelaxed )
   other[ 0 ].relax( true , eNoMod );

  auto & box = *second;
  box[ 0 ].set_variable( pb.x , eNoMod );
  box[ 0 ].set_lhs( 0 , eNoMod );
  box[ 0 ].set_rhs( 10 , eNoMod );
  pb.mine->add_static_constraint( box , "box" );
  owned( pb.mine->get_static_constraint_groups() , & box );
  }
 else {
  auto & other = * new std::vector< LBConstraint >( 1 );
  other[ 0 ].set_variable( pb.x , eNoMod );
  other[ 0 ].set_lhs( 2 , eNoMod );
  theirs->add_static_constraint( other , "other" );
  owned( theirs->get_static_constraint_groups() , & other );
  if( where == kRelaxed )
   other[ 0 ].relax( true , eNoMod );
  }

 auto & row = * new std::vector< FRowConstraint >( 1 );
 row[ 0 ].set_function( new LinearFunction(
			    { std::make_pair( pb.x , 1.0 ) } ) , eNoMod );
 row[ 0 ].set_lhs( - Inf< double >() , eNoMod );
 row[ 0 ].set_rhs( undo ? 6.5 : 2.5 , eNoMod );
 pb.mine->add_static_constraint( row , "row" );
 owned( pb.mine->get_static_constraint_groups() , & row );

 auto obj = new FRealObjective( pb.mine , new LinearFunction(
			    { std::make_pair( pb.x , 1.0 ) } ) );
 obj->set_sense( Objective::eMax , eNoMod );
 pb.mine->set_objective( obj , eNoMod );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// the value of the relaxation solved by \p s, NaN if not kOK

static double solve( MILPRelaxationSolver * s )
{
 return( s->compute() == Solver::kOK ? double( s->get_var_value() ) : NAN );
 }

/*--------------------------------------------------------------------------*/
/// the type and the datum of the child of direction \p dir of \p ch

static std::pair< int , double > child( const std::vector< Change * > & ch ,
					int dir )
{
 for( auto c : ch )
  if( auto mc = dynamic_cast< MILPRelaxationChange * >( c ) )
   if( mc->get_branching() && ( mc->get_branching()->dir == dir ) )
    return( std::make_pair( mc->get_type() , mc->get_data().empty() ?
			    double( NAN ) : mc->get_data()[ 0 ] ) );
 return( std::make_pair( int( AbstractChange::eEmpty ) , double( NAN ) ) );
 }

/*--------------------------------------------------------------------------*/
/// solves the problem \p undo (or "fixing") with each Solver of \p pb.mine,
/// branching at the root; returns the number of failures

static int check( const std::string & what , bool undo ,
		  const Problem & pb )
{
 int failures = 0;
 for( auto solver : pb.mine->get_registered_solvers() ) {
  auto s = dynamic_cast< MILPRelaxationSolver * >( solver );
  if( ! s ) {
   std::cout << solver->classname() << " is not a MILPRelaxationSolver"
	     << std::endl;
   ++failures;
   continue;
   }

  const double root = solve( s );
  bool ok = ( std::abs( root - ( undo ? 6.5 : 2.5 ) ) <= 1e-6 );
  std::cout << s->classname() << ", " << what << ": root " << root;
  auto ch = ok ? s->branch() : std::vector< Change * >();

  if( undo ) {
   double down = NAN , back = NAN;
   for( auto c : ch ) {
    auto mc = dynamic_cast< MILPRelaxationChange * >( c );
    if( mc && mc->get_branching() && ( mc->get_branching()->dir == 0 ) ) {
     auto u = s->apply( c , true );
     down = solve( s );
     if( u ) {
      s->apply( u );
      delete u;
      }
     back = solve( s );
     }
    }
   ok = ok && ( std::abs( down - 6 ) <= 1e-6 ) &&
                ( std::abs( back - 6.5 ) <= 1e-6 );
   std::cout << ", down child " << down << ", after its undo " << back;
   }
  else {
   const auto dn = child( ch , 0 );
   const auto up = child( ch , 1 );
   ok = ok && ( dn.first == AbstractChange::eChgUB ) && ( dn.second == 2 ) &&
                ( up.first == AbstractChange::eChgLB ) && ( up.second == 3 );
   std::cout << ", down child type " << dn.first << " at " << dn.second
	     << ", up child type " << up.first << " at " << up.second;
   }

  for( auto c : ch )
   delete c;
  std::cout << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;
  }
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "LPPar-branch.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
					   Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

 int failures = 0;
 for( const bool undo : { true , false } )
  for( const auto where : { kFather , kExcluded , kRelaxed } ) {
   const std::string what = std::string( undo ? "undo" : "fixing" ) +
    ( where == kFather ? ", in the father" :
      where == kExcluded ? ", in the excluded sub-Block" : ", relaxed" );
   auto pb = make_problem( undo , where );
   std::unordered_set< Block * > excluded = { pb.child };
   auto cfg = bsc->clone();
   cfg->apply( pb.mine , where == kExcluded ? & excluded : nullptr );

   failures += check( what , undo , pb );

   cfg->clear();
   cfg->apply( pb.mine );
   delete cfg;
   delete pb.father;
   }

 delete bsc;

 std::cout << ( failures ? "Shit happened!!" : "All tests passed!!" )
	   << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File test_foreign_branching.cpp ------------------*/
/*--------------------------------------------------------------------------*/
