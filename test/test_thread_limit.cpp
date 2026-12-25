/*--------------------------------------------------------------------------*/
/*----------------------- File test_thread_limit.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the Solver of QPPar-threads.txt (CPXMILPSolver and
 * HiGHSMILPSolver) solve a problem also when no thread can be created, as
 * it happens to a process on a machine under heavy load whose user is at
 * its limit of the threads: CPLEX then fails with CPXERR_THREAD_FAILED, and
 * the scheduler of HiGHS throws std::system_error, and the solve has to be
 * run again on one thread [see CPXMILPSolver::solve_or_one_thread() and
 * HiGHSMILPSolver::run_highs()]. The QP is
 *
 *     min   sum_i ( x_i^2 - 4 x_i )
 *     s.t.  x_0 + x_1 <= 3
 *           x_2 <= 10
 *
 * and it goes through a few changes of the linear coefficients; after each
 * of them every Solver solves it twice, first with the limit on the
 * processes of the user (RLIMIT_NPROC, which counts the threads) lowered
 * to 1, so that no thread can be created, then with the limit given back.
 * The first solve of all comes under the limit, before the back-end has any
 * thread of its own. Both solves have to be kOK with the same value, and
 * intMaxThread has to keep the value of QPCfg-threads.txt. Where the limit
 * is not enforced (say, for root) the solves under it are ordinary ones,
 * and the test says so. The test is skipped (exit status 77) if the build
 * has none of the Solver.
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

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <string>
#include <system_error>
#include <thread>
#include <utility>
#include <vector>

#include <sys/resource.h>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

static constexpr int N = 3;

/// the threads that QPCfg-threads.txt gives to the back-end

static constexpr int Threads = 4;

/*--------------------------------------------------------------------------*/

/// the QP of the file comment; f gets its Objective

static AbstractBlock * make_problem( DQuadFunction * & f )
{
 auto b = new AbstractBlock;

 auto x = new std::vector< ColVariable >( N );
 b->add_static_variable( * x , "x" );

 auto rows = new std::vector< FRowConstraint >( 2 );
 const std::vector< std::vector< int > > vars = { { 0 , 1 } , { 2 } };
 const double rhs[] = { 3 , 10 };
 for( int i = 0 ; i < 2 ; ++i ) {
  LinearFunction::v_coeff_pair coeffs;
  for( int j : vars[ i ] )
   coeffs.emplace_back( & ( * x )[ j ] , 1 );
  ( * rows )[ i ].set_function( new LinearFunction( std::move( coeffs ) ) ,
                                eNoMod );
  ( * rows )[ i ].set_lhs( -Inf< double >() , eNoMod );
  ( * rows )[ i ].set_rhs( rhs[ i ] , eNoMod );
  }
 b->add_static_constraint( * rows , "rows" );

 DQuadFunction::v_coeff_triple terms;
 for( auto & xi : * x )
  terms.emplace_back( & xi , -4 , 1 );
 f = new DQuadFunction( std::move( terms ) );
 auto o = new FRealObjective( b , f );
 o->set_sense( Objective::eMin , eNoMod );
 b->set_objective( o , eNoMod );

 return( b );
 }

/*--------------------------------------------------------------------------*/

/// sets the soft limit on the processes of the user, threads comprised

static bool set_nproc( rlim_t soft )
{
 rlimit lim;
 if( getrlimit( RLIMIT_NPROC , & lim ) )
  return( false );
 lim.rlim_cur = soft;
 return( setrlimit( RLIMIT_NPROC , & lim ) == 0 );
 }

/*--------------------------------------------------------------------------*/

/// true if a thread can be created

static bool can_create_thread( void )
{
 try {
  std::thread t( []() {} );
  t.join();
  return( true );
  }
 catch( const std::system_error & ) {
  return( false );
  }
 }

/*--------------------------------------------------------------------------*/

/// the status and the value of a solve

static std::pair< int , double > solve( Solver * s )
{
 const int status = s->compute();
 return( std::make_pair( status , ( status == Solver::kOK ) ?
                          double( s->get_var_value() ) : std::nan( "" ) ) );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "QPPar-threads.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                          Configuration::deserialize( fn ) );
 Block::Index there = 0;  // all those in the build are run, at least one
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );
 std::vector< std::string > names;  // of the Solver, in their order
 for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
  names.push_back( bsc->get_SolverName( i ) );

 DQuadFunction * f;
 auto b = make_problem( f );
 bsc->apply( b );
 bsc->clear();  // kept, clear()-ed, for the final cleanup
 const std::vector< Solver * > solvers( b->get_registered_solvers().begin() ,
				  b->get_registered_solvers().end() );

 rlimit saved;
 if( getrlimit( RLIMIT_NPROC , & saved ) ) {
  std::cerr << "test_thread_limit: getrlimit() failed" << std::endl;
  return( 1 );
  }

 // the change of the linear coefficients before each pair of solves
 const std::vector< std::pair< std::string , std::function< void() > > >
  steps = {
  { "first solve" , [](){} } ,
  { "x_2 pushed up" , [ & ]() { f->modify_term( 2 , -6 , 1 ); } } ,
  { "x_0 pushed down" , [ & ]() { f->modify_term( 0 , -1 , 1 ); } } ,
  { "x_1 pushed up" , [ & ]() { f->modify_term( 1 , -8 , 1 ); } }
  };

 bool ok = true;
 bool enforced = true;
 for( const auto & [ what , change ] : steps ) {
  change();

  for( std::size_t i = 0 ; i < solvers.size() ; ++i ) {
   auto s = solvers[ i ];
   if( ! set_nproc( 1 ) ) {
    std::cerr << "test_thread_limit: setrlimit() failed" << std::endl;
    return( 1 );
    }
   if( can_create_thread() )
    enforced = false;
   const auto limited = solve( s );
   setrlimit( RLIMIT_NPROC , & saved );

   const auto unlimited = solve( s );

   const bool good = ( limited.first == Solver::kOK ) &&
    ( unlimited.first == Solver::kOK ) &&
    ( std::abs( limited.second - unlimited.second ) <=
      1e-6 * ( 1 + std::abs( unlimited.second ) ) );
   std::cout << what << ", " << names[ i ] << ": with no thread "
	     << limited.first << " " << limited.second << ", with threads "
	     << unlimited.first << " " << unlimited.second
	     << ( good ? "" : "  <-- WRONG" ) << std::endl;
   ok &= good;
   }
  }

 for( std::size_t i = 0 ; i < solvers.size() ; ++i ) {
  const int threads = solvers[ i ]->get_int_par( Solver::intMaxThread );
  if( threads != Threads ) {
   std::cout << names[ i ] << ": intMaxThread is " << threads
	     << " after the solves, not " << Threads << "  <-- WRONG"
	     << std::endl;
   ok = false;
   }
  }

 if( ! enforced )
  std::cout << "the limit on the threads is not enforced here (say, for "
               "root): the solves under it were ordinary ones" << std::endl;

 bsc->apply( b );
 delete bsc;
 delete b;

 std::cout << ( ok ? "test_thread_limit: OK" : "test_thread_limit: FAILED" )
           << std::endl;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_thread_limit.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
