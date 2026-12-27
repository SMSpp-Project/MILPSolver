/*--------------------------------------------------------------------------*/
/*----------------------- File test_lazy_dynamic.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the lazy constraint separation [see intCutSepPar] of each
 * :MILPSolver of MILPPar-lazy.txt of the build on a column added after the
 * load, which follows the slack of a ranged row in a back-end that gives
 * one to each such row. The problem is
 *
 *     min  x_1 + x_2 - y
 *     s.t. 1 <= x_1 + x_2 <= 2 ,  x_1 + x_2 + y <= 13 ,  x , y natural
 *
 * with y dynamic, added in the second row after a first solve without it,
 * whose value is 1. The Block separates the lazy constraint y <= 2, read
 * on the value that the Solver writes in y, so that the optimum is - 1,
 * with x_1 + x_2 = 1 and y = 2, while - 11 says that the Solver read in y
 * the value of another column, or gave the lazy constraint to another
 * column. Each Solver has its own copy of the Block, so that none finds
 * the lazy constraint already there.
 *
 * Before the solve with y, the separation throws once: the exception must
 * not cross the code of the back-end, in which callback it is thrown, but
 * come out of compute() as it was, with the Block given back, so that the
 * next solve finds the optimum.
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
#include <list>
#include <stdexcept>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/// the Block of the file comment, separating y <= 2

class LazyBlock : public OwnBlock
{
 public:

 // the containers and the Objective are the Block's, which deletes them
 LazyBlock( void ) : OwnBlock() {
  auto & x = * new std::vector< ColVariable >( 2 );
  for( auto & xi : x )
   xi.set_type( ColVariable::kNatural , eNoMod );
  add_static_variable( x , "x" );
  owned( get_static_variable_groups() , & x );
  y = new std::list< ColVariable >();
  add_dynamic_variable( * y , "y" );
  owned( get_dynamic_variable_groups() , y );

  auto & rows = * new std::vector< FRowConstraint >( 2 );
  for( auto & r : rows ) {
   lin.push_back( new LinearFunction( LinearFunction::v_coeff_pair{
				  { & x[ 0 ] , 1.0 } , { & x[ 1 ] , 1.0 } } ) );
   r.set_function( lin.back() , eNoMod );
   }
  rows[ 0 ].set_lhs( 1 , eNoMod );
  rows[ 0 ].set_rhs( 2 , eNoMod );
  rows[ 1 ].set_lhs( - Inf< double >() , eNoMod );
  rows[ 1 ].set_rhs( 13 , eNoMod );
  add_static_constraint( rows , "rows" );
  owned( get_static_constraint_groups() , & rows );
  cuts = new std::list< FRowConstraint >();
  add_dynamic_constraint( * cuts , "cuts" );
  owned( get_dynamic_constraint_groups() , cuts );

  obj = new LinearFunction( LinearFunction::v_coeff_pair{
				  { & x[ 0 ] , 1.0 } , { & x[ 1 ] , 1.0 } } );
  auto o = new FRealObjective( this , obj );
  o->set_sense( Objective::eMin , eNoMod );
  set_objective( o , eNoMod );
  }

 /// adds y, in the second row and with cost - 1
 void add_y( void ) {
  std::list< ColVariable > more( 1 );
  more.front().set_type( ColVariable::kNatural , eNoMod );
  add_dynamic_variables( * y , more );
  lin[ 1 ]->add_variable( & y->back() , 1.0 );
  obj->add_variable( & y->back() , -1.0 );
  }

 /// adds y <= 2 if the value of y violates it, or throws if fail is set
 void generate_dynamic_constraints( Configuration * dycc = nullptr )
  override {
  if( fail )
   throw( std::runtime_error( "LazyBlock: separation failed" ) );
  if( y->empty() || ( y->back().get_value() <= 2 + 1e-6 ) )
   return;
  std::list< FRowConstraint > cut( 1 );
  cut.front().set_function( new LinearFunction(
		    LinearFunction::v_coeff_pair{ { & y->back() , 1.0 } } ) ,
			    eNoMod );
  cut.front().set_lhs( - Inf< double >() , eNoMod );
  cut.front().set_rhs( 2 , eNoMod );
  add_dynamic_constraints( * cuts , cut );
  }

 std::list< ColVariable > * y = nullptr;
 std::list< FRowConstraint > * cuts = nullptr;
 std::vector< LinearFunction * > lin;
 LinearFunction * obj = nullptr;
 bool fail = false;
 };

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/
/// solves with \p s, checking the value against \p star

static bool solve( Solver * s , const std::string & what , double star )
{
 int status;
 try {
  status = s->compute();
  }
 catch( std::exception & e ) {
  std::cout << what << ": " << e.what() << " -> KO" << std::endl;
  return( false );
  }
 const bool ok = ( status == Solver::kOK ) &&
		 ( std::abs( s->get_var_value() - star ) <= 1e-6 );
 std::cout << what << ": status " << status << ", value "
	   << s->get_var_value() << " against " << star
	   << ( ok ? " -> OK" : " -> KO" ) << std::endl;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// solves with \p s, whose separation throws: the exception must come out

static bool solve_throwing( Solver * s , const std::string & what )
{
 bool ok = false;
 try {
  const auto status = s->compute();
  std::cout << what << ": status " << status << " with no exception";
  }
 catch( std::runtime_error & e ) {
  ok = ( std::string( e.what() ) == "LazyBlock: separation failed" );
  std::cout << what << ": " << e.what();
  }
 catch( std::exception & e ) {
  std::cout << what << ": another exception: " << e.what();
  }
 std::cout << ( ok ? " -> OK" : " -> KO" ) << std::endl;
 return( ok );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "MILPPar-lazy.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
				      Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 // with none of the :MILPSolver of MILPPar-lazy.txt the test has nothing
 // to do, and exits with 77, which ctest reads as "skipped"
 if( bsc && ( ! there ) ) {
  std::cout << "no :MILPSolver in this build" << std::endl;
  delete bsc;
  return( 77 );
  }
 keep_available_Solvers( bsc , fn , there );

 int failures = 0;
 for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i ) {
  const auto name = bsc->get_SolverName( i );
  auto block = new LazyBlock;
  auto s = Solver::new_Solver( name );
  s->set_ComputeConfig( bsc->get_SolverConfig( i ) );
  block->register_Solver( s );

  if( ! solve( s , name + ", without y" , 1 ) )
   ++failures;
  block->add_y();
  block->fail = true;
  if( ! solve_throwing( s , name + ", separation throwing" ) )
   ++failures;
  block->fail = false;
  if( ! solve( s , name + ", with y" , -1 ) )
   ++failures;

  block->unregister_Solver( s );
  delete s;
  delete block;
  }

 delete bsc;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_lazy_dynamic.cpp --------------------*/
/*--------------------------------------------------------------------------*/
