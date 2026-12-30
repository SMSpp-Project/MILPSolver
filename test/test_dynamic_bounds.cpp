/*--------------------------------------------------------------------------*/
/*--------------------- File test_dynamic_bounds.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Main for testing that a :MILPSolver gives the reduced costs to the dynamic
 * OneVarConstraint added and removed after the problem has been loaded
 *
 * The program is
 *
 *     min  - x0 - 2 x1  s.t.  x0 + x1 <= 1.5 ,  x0 >= 0 ,  0 <= x1 <= 1
 *
 * with the LBConstraint of x0 and the BoxConstraint of x1 static, and a
 * dynamic group of UBConstraint. Its optimum is -2.5 at ( x0 , x1 ) =
 * ( 0.5 , 1 ), where the dual of the row is 1 and the reduced costs are 0 for
 * x0 and -1 for x1. With the UBConstraint x0 <= 0.25 in the dynamic group the
 * optimum is -2.25 at ( 0.25 , 1 ), the row is slack and the reduced costs are
 * -1 for x0, which goes to that bound, and -2 for x1. The bound is in the
 * group at the load, then it is removed, added again and removed again. At
 * each step the duals of the row and of all the bounds there are are checked
 * (in absolute value, as in test_reduced_costs.cpp).
 *
 * The removed UBConstraint belongs to the BlockModRmv that removes it, and
 * dies with it once every Solver has processed it: all the Solver are made
 * to compute() before any of them is asked its duals, so that a :MILPSolver
 * still keeping the removed bound among the bounds of the column writes into
 * freed memory, which AddressSanitizer reports.
 *
 * Every :MILPSolver of LPPar-all.txt that the build has is attached to the
 * Block at once.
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
#include <string>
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

/// the tolerance of every comparison, that of the interior-point back-ends

static constexpr double Eps = 1e-5;

/*--------------------------------------------------------------------------*/
/*------------------------------- TYPES ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// the program of the file comment

struct Problem {
 OwnBlock * root;
 std::vector< ColVariable > * x;
 std::vector< LBConstraint > * x0lb;
 std::vector< BoxConstraint > * x1b;
 std::vector< FRowConstraint > * row;
 std::list< UBConstraint > * x0ub;
 };

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static Problem make_problem( void )
{
 Problem pb;
 pb.root = new OwnBlock();
 auto ab = pb.root;

 pb.x = new std::vector< ColVariable >( 2 );
 ab->add_static_variable( *pb.x , "x" );
 owned( ab->get_static_variable_groups() , pb.x );
 auto & x = *pb.x;

 pb.x0lb = new std::vector< LBConstraint >( 1 );
 (*pb.x0lb)[ 0 ].set_variable( & x[ 0 ] , eNoMod );
 (*pb.x0lb)[ 0 ].set_lhs( 0 , eNoMod );
 ab->add_static_constraint( *pb.x0lb , "x0_lb" );
 owned( ab->get_static_constraint_groups() , pb.x0lb );

 pb.x1b = new std::vector< BoxConstraint >( 1 );
 (*pb.x1b)[ 0 ].set_variable( & x[ 1 ] , eNoMod );
 (*pb.x1b)[ 0 ].set_lhs( 0 , eNoMod );
 (*pb.x1b)[ 0 ].set_rhs( 1 , eNoMod );
 ab->add_static_constraint( *pb.x1b , "x1_bound" );
 owned( ab->get_static_constraint_groups() , pb.x1b );

 pb.row = new std::vector< FRowConstraint >( 1 );
 (*pb.row)[ 0 ].set_function( new LinearFunction(
  { std::make_pair( & x[ 0 ] , 1.0 ) , std::make_pair( & x[ 1 ] , 1.0 ) } ) ,
			      eNoMod );
 (*pb.row)[ 0 ].set_lhs( -Inf< double >() , eNoMod );
 (*pb.row)[ 0 ].set_rhs( 1.5 , eNoMod );
 ab->add_static_constraint( *pb.row , "row" );
 owned( ab->get_static_constraint_groups() , pb.row );

 pb.x0ub = new std::list< UBConstraint >( 1 );
 pb.x0ub->front().set_variable( & x[ 0 ] , eNoMod );
 pb.x0ub->front().set_rhs( 0.25 , eNoMod );
 ab->add_dynamic_constraint( *pb.x0ub , "x0_ub" );
 owned( ab->get_dynamic_constraint_groups() , pb.x0ub );

 auto obj = new FRealObjective( ab , new LinearFunction(
  { std::make_pair( & x[ 0 ] , -1.0 ) ,
    std::make_pair( & x[ 1 ] , -2.0 ) } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 ab->set_objective( obj , eNoMod );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// adds the UBConstraint x0 <= 0.25 to the dynamic group

static void add_bound( Problem & pb )
{
 std::list< UBConstraint > nb( 1 );
 nb.front().set_variable( & (*pb.x)[ 0 ] , eNoMod );
 nb.front().set_rhs( 0.25 , eNoMod );
 pb.root->add_dynamic_constraints( *pb.x0ub , nb );
 }

/*--------------------------------------------------------------------------*/
/// solves with all the Solver, then checks the duals of each of them
/** \p bounded tells whether the UBConstraint of x0 is there; returns the
 * number of Solver whose results are wrong. */

static int check( const std::string & what , Problem & pb ,
		  const std::vector< std::string > & names , bool bounded )
{
 const auto & solvers = pb.root->get_registered_solvers();
 std::vector< int > status;
 for( auto s : solvers )
  status.push_back( static_cast< CDASolver * >( s )->compute() );

 const double value = bounded ? -2.25 : -2.5;
 int failures = 0;
 std::size_t i = 0;
 for( auto s : solvers ) {
  auto solver = static_cast< CDASolver * >( s );
  std::cout << what << ", " << names[ i ] << ": ";
  if( status[ i++ ] != Solver::kOK ) {
   std::cout << "status " << status[ i - 1 ] << " -> Error" << std::endl;
   ++failures;
   continue;
   }

  solver->get_var_solution();
  solver->get_dual_solution();

  bool ok = true;
  if( std::abs( solver->get_var_value() - value ) > Eps ) {
   std::cout << "value " << solver->get_var_value() << " != " << value
	     << " ";
   ok = false;
   }

  auto cmp = [ & ok ]( const char * name , double dual , double right ) {
   if( std::abs( std::abs( dual ) - right ) > Eps ) {
    std::cout << "dual of " << name << " " << dual << " != " << right << " ";
    ok = false;
    }
   };

  cmp( "the row" , (*pb.row)[ 0 ].get_dual() , bounded ? 0 : 1 );
  cmp( "x0 >= 0" , (*pb.x0lb)[ 0 ].get_dual() , 0 );
  cmp( "0 <= x1 <= 1" , (*pb.x1b)[ 0 ].get_dual() , bounded ? 2 : 1 );
  if( bounded )
   cmp( "x0 <= 0.25" , pb.x0ub->front().get_dual() , 1 );

  std::cout << ( ok ? "-> OK" : "-> Error" ) << std::endl;
  if( ! ok )
   ++failures;
  }

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "LPPar-all.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
					   Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

 std::vector< std::string > names;
 for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
  names.push_back( bsc->get_SolverName( i ) );

 auto pb = make_problem();
 bsc->apply( pb.root );
 bsc->clear();  // kept, clear()-ed, for the final cleanup

 int failures = check( "loaded" , pb , names , true );

 pb.root->remove_dynamic_constraint( *pb.x0ub , pb.x0ub->begin() );
 failures += check( "x0 <= 0.25 removed" , pb , names , false );

 add_bound( pb );
 failures += check( "x0 <= 0.25 added" , pb , names , true );

 pb.root->remove_dynamic_constraint( *pb.x0ub , pb.x0ub->begin() );
 failures += check( "x0 <= 0.25 removed again" , pb , names , false );

 bsc->apply( pb.root );
 delete bsc;
 delete pb.root;

 std::cout << ( failures ? "Shit happened!!" : "All tests passed!!" )
	   << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_dynamic_bounds.cpp --------------------*/
/*--------------------------------------------------------------------------*/
