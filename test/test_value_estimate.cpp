/*--------------------------------------------------------------------------*/
/*---------------------- File test_value_estimate.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the estimate of the optimal value that set_value_estimate() gives
 * to a :MILPSolver [see compute() in MILPSolver.h] on the knapsack, with a
 * constant in the objective,
 *
 *     max   1000 + sum_i p_i x_i
 *     s.t.  sum_i w_i x_i <= 157 , x_i in { 0 , 1 } , i = 0 , ... , 29
 *
 * with w_i = 10 + ( 37 i mod 23 ) and p_i = w_i + ( 11 i mod 7 ), whose
 * optimum is 1201, and on the same problem as a minimization, the objective
 * and the constant with the opposite sign, whose optimum is -1201.
 *
 * Each Solver of MILPPar-estimate.txt that is in the factory is attached to
 * either problem and solves it six times: with no estimate; with a valid
 * one, whose end on the side of the solutions is 0.5 worse than the optimum;
 * with a valid one whose end is the optimum itself; with a wrong one, whose
 * end is 10 better than the optimum, so that no solution is within it; with
 * one whose end on the side of the solutions is infinite and the other end
 * wrong, 10 worse than the optimum, which is neither read nor kept; and
 * with none again. Each solve has to give kOK and the optimal value. The
 * Solver that give the estimate to their back-end (CPXMILPSolver,
 * GRBMILPSolver and SCIPMILPSolver in either sense, HiGHSMILPSolver when
 * minimizing) have to do so in the three solves with an end on the side of
 * the solutions and in no other [see MILPSolver::get_num_estimate_limits()],
 * i.e., an estimate serves one compute() only, and to solve again without
 * it after the wrong one and after no other [see
 * MILPSolver::get_num_estimate_retries()]; the others give it to nobody.
 * The test is skipped (exit status 77) if no Solver is in the factory.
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
#include <exception>
#include <iostream>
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

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

static constexpr int N = 30;

static constexpr double C = 1000;     // the constant of the objective

static constexpr double Opt = 1201;   // the optimal value, maximizing

/*--------------------------------------------------------------------------*/
// the knapsack, maximizing or minimizing

static AbstractBlock * knapsack( bool max )
{
 auto block = new AbstractBlock;
 auto & x = * new std::vector< ColVariable >( N );
 for( auto & xi : x )
  xi.set_type( ColVariable::kBinary , eNoMod );
 block->add_static_variable( x , "x" );

 const double s = max ? 1 : -1;
 LinearFunction::v_coeff_pair wx , px;
 for( int i = 0 ; i < N ; ++i ) {
  const double w = 10 + ( 37 * i ) % 23;
  wx.push_back( { & x[ i ] , w } );
  px.push_back( { & x[ i ] , s * ( w + ( 11 * i ) % 7 ) } );
  }

 auto & cap = * new FRowConstraint;
 cap.set_function( new LinearFunction( std::move( wx ) ) );
 cap.set_lhs( - Inf< double >() );
 cap.set_rhs( 157 );
 block->add_static_constraint( cap , "capacity" );

 auto obj = new FRealObjective( block ,
                                new LinearFunction( std::move( px ) ,
                                                    s * C ) );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 return( block );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "MILPPar-estimate.txt";
 const double inf = Inf< double >();

 int failures = 0;
 for( const bool max : { true , false } ) {
  auto bsc = dynamic_cast< BlockSolverConfig * >(
                                           Configuration::deserialize( fn ) );
  Block::Index there = 0;
  if( bsc )
   for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
    if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
     ++there;
  keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

  auto block = knapsack( max );
  bsc->apply( block );
  bsc->clear();  // the clear()-ed BlockSolverConfig is for the cleanup

  const double opt = max ? Opt : - Opt;
  // a value d better than the optimum, which is larger when maximizing
  const auto better = [ max , opt ]( double d ) {
   return( max ? opt + d : opt - d );
   };

  for( auto slv : block->get_registered_solvers() ) {
   auto s = dynamic_cast< MILPSolver * >( slv );
   if( ! s ) {
    std::cerr << "Error: " << slv->classname() << " is not a MILPSolver"
              << std::endl;
    return( 1 );
    }

   const std::string name = s->classname();
   const bool gives = ( name == "CPXMILPSolver" ) ||
                      ( name == "GRBMILPSolver" ) ||
                      ( name == "SCIPMILPSolver" ) ||
                      ( ( name == "HiGHSMILPSolver" ) && ( ! max ) );

   // the end of the estimate on the side of the solutions, as a distance
   // better than the optimum, NaN for no estimate, and whether the solve
   // with it has to be done again without it; with other, it is the other
   // end that is given that distance worse than the optimum, i.e., wrong,
   // the end on the side of the solutions being infinite
   struct Case { double d; bool retry; bool other; const char * what; };
   const std::vector< Case > cases = {
    { NAN , false , false , "no estimate" } ,
    { -0.5 , false , false , "valid estimate" } ,
    { 0 , false , false , "estimate at the optimum" } ,
    { 10 , true , false , "wrong estimate" } ,
    { 10 , false , true , "wrong other end" } ,
    { NAN , false , false , "no estimate again" } };

   for( const auto & cs : cases ) {
    const bool est = ( ! std::isnan( cs.d ) ) && ( ! cs.other );
    if( est ) {  // the other end is infinite
     const double end = better( cs.d );
     if( max )
      s->set_value_estimate( end , inf );
     else
      s->set_value_estimate( - inf , end );
     }
    if( cs.other ) {  // the end on the side of the solutions is infinite
     const double end = better( - cs.d );
     if( max )
      s->set_value_estimate( - inf , end );
     else
      s->set_value_estimate( end , inf );
     }

    const auto limits = s->get_num_estimate_limits();
    const auto retries = s->get_num_estimate_retries();

    std::cout << name << ( max ? ", max, " : ", min, " ) << cs.what
              << ": ";
    bool ok;
    try {
     const auto st = s->compute();
     const double v = ( st == Solver::kOK ) ? s->get_var_value() : NAN;
     std::cout << "status " << st << ", value " << v;
     const long dl = s->get_num_estimate_limits() - limits;
     const long dr = s->get_num_estimate_retries() - retries;
     std::cout << ", limits +" << dl << ", retries +" << dr;
     ok = ( st == Solver::kOK ) && ( std::abs( v - opt ) <= 1e-6 * Opt ) &&
          ( dl == ( ( est && gives ) ? 1 : 0 ) ) &&
          ( dr == ( ( est && gives && cs.retry ) ? 1 : 0 ) );
     }
    catch( const std::exception & e ) {
     std::cout << "threw \"" << e.what() << "\"";
     ok = false;
     }

    std::cout << ( ok ? " -> OK" : " -> KO" ) << std::endl;
    if( ! ok )
     ++failures;
    }
   }

  bsc->apply( block );
  delete bsc;
  delete block;
  }

 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File test_value_estimate.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
