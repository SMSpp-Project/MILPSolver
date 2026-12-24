/*--------------------------------------------------------------------------*/
/*------------------------- File test_rounding.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the rounding of the solution of the relaxation of a
 * MILPRelaxationSolver [see MILPRelaxationSolver::intRoundRelaxation] on
 * the MIP
 *
 *     min   3 x + 0.25 x^2 + 4 y
 *     s.t.  2 x + y >= 3.4 (= 3.4) , 0 <= x <= 10 , 0 <= y <= u ,
 *           x integer
 *
 * with the row an inequality and u = 10 in the first problem, an equality
 * and u = 0.5 in the second. The relaxation of both has the solution
 * x = 1.7, y = 0, of value 5.8225; its rounding x = 2 is feasible in the
 * first, of value 7 + 4 y with the y of the relaxation, and in the second
 * no rounding of x is.
 *
 * Each Solver of MILPPar-round.txt that is in the factory solves the
 * relaxation of either problem, which has to end kOK, and has to give two
 * children by branch(), since the relaxation does not solve the node;
 * then, with the rounding (LPCfg-round.txt), the first problem has to have
 * a true solution, which get_true_var_solution() writes in the Block, with
 * x = 2 and the value of the objective at it, about 7, and the second
 * none; with no rounding (LPCfg-round-off.txt), and with an upper cutoff
 * of 6.5 that the rounding does not beat (LPCfg-round-cutoff.txt),
 * neither has one. The test is skipped (exit status 77) if no Solver is in
 * the factory.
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
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPRelaxationSolver.h"

#include "OneVarConstraint.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
// the MIP, whose row is an equality and y <= 0.5 if eq

static AbstractBlock * make_problem( bool eq ,
				     std::vector< ColVariable > * & xy )
{
 auto block = new AbstractBlock;
 auto & v = * ( xy = new std::vector< ColVariable >( 2 ) );
 v[ 0 ].set_type( ColVariable::kInteger , eNoMod );
 block->add_static_variable( v , "xy" );

 auto & box = * new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  box[ i ].set_variable( & v[ i ] );
  box[ i ].set_lhs( 0 );
  box[ i ].set_rhs( ( i && eq ) ? 0.5 : 10 );
  }
 block->add_static_constraint( box , "box" );

 auto & row = * new FRowConstraint;
 LinearFunction::v_coeff_pair a = { { & v[ 0 ] , 2 } , { & v[ 1 ] , 1 } };
 row.set_function( new LinearFunction( std::move( a ) ) );
 row.set_lhs( 3.4 );
 row.set_rhs( eq ? 3.4 : Inf< double >() );
 block->add_static_constraint( row , "row" );

 DQuadFunction::v_coeff_triple c = { { & v[ 0 ] , 3 , 0.25 } ,
				      { & v[ 1 ] , 4 , 0 } };
 auto obj = new FRealObjective( block ,
				new DQuadFunction( std::move( c ) ) );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 return( block );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "MILPPar-round.txt";

 int failures = 0;
 for( const bool eq : { false , true } ) {
  auto bsc = dynamic_cast< BlockSolverConfig * >(
                                           Configuration::deserialize( fn ) );
  Block::Index there = 0;
  if( bsc )
   for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
    if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
     ++there;
  keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

  std::vector< ColVariable > * xy = nullptr;
  auto block = make_problem( eq , xy );
  const auto & v = * xy;
  bsc->apply( block );
  bsc->clear();  // the clear()-ed BlockSolverConfig is for the cleanup

  for( auto slv : block->get_registered_solvers() ) {
   auto s = dynamic_cast< MILPRelaxationSolver * >( slv );
   if( ! s ) {
    std::cerr << "Error: " << slv->classname() << " is not a "
              << "MILPRelaxationSolver" << std::endl;
    return( 1 );
    }
   const bool round = s->get_int_par(
			    MILPRelaxationSolver::intRoundRelaxation );
   const bool cut = ( s->get_dbl_par( Solver::dblUpCutOff ) == 6.5 );
   const std::string what = slv->classname() +
    ( eq ? " (equality" : " (inequality" ) +
    ( cut ? ", cutoff)" : round ? ", rounding)" : ", no rounding)" );
   bool ok = true;

   const int st = s->compute();
   if( st != Solver::kOK ) {
    std::cout << what << ": status " << st << std::endl;
    ok = false;
    }
   else {
    const bool expect = round && ( ! cut ) && ( ! eq );
    const bool has = s->has_true_var_solution();
    const double ub = s->get_true_ub();
    std::cout << what << ": relaxation " << s->get_lb()
              << ", true solution " << ( has ? "" : "none " ) << ub;
    if( has != expect )
     ok = false;
    if( expect ) {
     block->lock( s );
     s->get_true_var_solution();
     block->unlock( s );
     const double x = v[ 0 ].get_value() , y = v[ 1 ].get_value();
     std::cout << " at ( " << x << " , " << y << " )";
     ok = ok && ( x == 2 ) && ( std::abs( y ) <= 1e-6 ) &&
          ( std::abs( ub - ( 3 * x + 0.25 * x * x + 4 * y ) ) <= 1e-12 );
     }
    else
     ok = ok && ( ub == Inf< double >() );

    // the rounding does not solve the node
    auto ch = s->branch();
    std::cout << ", " << ch.size() << " children";
    ok = ok && ( ch.size() == 2 );
    for( auto c : ch )
     delete c;
    std::cout << std::endl;
    }

   std::cout << what << ( ok ? " -> OK" : " -> KO" ) << std::endl;
   if( ! ok )
    ++failures;
   }

  bsc->apply( block );
  delete bsc;
  delete block;
  }

 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_rounding.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
