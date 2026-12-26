/*--------------------------------------------------------------------------*/
/*----------------------- File test_thread_limit.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the Solver of QPPar-threads.txt (CPXMILPSolver,
 * HiGHSMILPSolver and MOSEKMILPSolver) solve a problem also when their
 * threads cannot be created, as it happens to a process on a machine under
 * heavy load whose user is at its limit of the threads, or to a process at
 * its limit of address space: CPLEX then fails with CPXERR_THREAD_FAILED,
 * the scheduler of HiGHS throws std::system_error, and the pool of MOSEK
 * ends the process, and the solve has to be run on one thread [see
 * CPXMILPSolver::solve_or_one_thread(), HiGHSMILPSolver::run_highs() and
 * MILPSolver::can_create_threads()]. The QP is
 *
 *     min   sum_i ( x_i^2 - 4 x_i )
 *     s.t.  x_0 + x_1 <= 3
 *           x_2 <= 10
 *           x_{j-1} + x_j <= 3      j = 3, ..., N - 1
 *
 * with N = 30, large enough for MOSEK to start its pool, and it goes
 * through a few changes of the linear coefficients; after each of them
 * every Solver solves it three times: first with the limit on the address
 * space (RLIMIT_AS) lowered to what the process uses plus Room, which the
 * first threads of a pool take, then with the limit on the processes of
 * the user (RLIMIT_NPROC, which counts the threads) lowered to 1, so that
 * no thread can be created, then with the limits given back. The first
 * solve of all comes under a limit, before the back-end has any thread of
 * its own. The three solves have to be kOK with the same value, and
 * intMaxThread has to keep the value of QPCfg-threads.txt. Where the limit
 * on the processes is not enforced (say, for root) the solves under it are
 * ordinary ones, and where the address space of the process is not known
 * (no /proc/self/statm), or is not the one that the limit counts (the
 * limit leaves no room for half of Room, or a back-end runs out of memory
 * under it before it creates its threads), there is no solve under the
 * limit on it; the test says so. The test is skipped (exit status 77) if
 * the build has none of the Solver.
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
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <new>
#include <string>
#include <system_error>
#include <thread>
#include <utility>
#include <vector>

#include <sys/resource.h>
#include <unistd.h>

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

static constexpr int N = 30;

/// the threads that QPCfg-threads.txt gives to the back-end

static constexpr int Threads = 4;

/*--------------------------------------------------------------------------*/

/// the QP of the file comment; f gets its Objective

static AbstractBlock * make_problem( DQuadFunction * & f )
{
 auto b = new AbstractBlock;

 auto x = new std::vector< ColVariable >( N );
 b->add_static_variable( * x , "x" );

 // x_0 + x_1 <= 3, x_2 <= 10 and x_{j-1} + x_j <= 3 for j >= 3
 std::vector< std::vector< int > > vars = { { 0 , 1 } , { 2 } };
 std::vector< double > rhs = { 3 , 10 };
 for( int j = 3 ; j < N ; ++j ) {
  vars.push_back( { j - 1 , j } );
  rhs.push_back( 3 );
  }
 auto rows = new std::vector< FRowConstraint >( vars.size() );
 for( std::size_t i = 0 ; i < vars.size() ; ++i ) {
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

/// the room left in the address space of the process under its limit, for
/// a few threads only

static constexpr rlim_t Room = rlim_t( 16 ) << 20;

/*--------------------------------------------------------------------------*/

/// sets the soft limit on the resource r

static bool set_limit( int r , rlim_t soft )
{
 rlimit lim;
 if( getrlimit( r , & lim ) )
  return( false );
 lim.rlim_cur = soft;
 return( setrlimit( r , & lim ) == 0 );
 }

/*--------------------------------------------------------------------------*/

/// the bytes of the address space of the process, 0 if they are not known

static rlim_t address_space( void )
{
 std::ifstream statm( "/proc/self/statm" );
 rlim_t pages = 0;
 if( ! ( statm >> pages ) )
  return( 0 );
 return( pages * rlim_t( sysconf( _SC_PAGESIZE ) ) );
 }

/*--------------------------------------------------------------------------*/

/// true if half of Room can be allocated, i.e., if the limit on the address
/// space leaves the room it is meant to, which it does not where the
/// address space that /proc/self/statm gives is not the one that the limit
/// counts (e.g., in WSL 1)

static bool has_room( void )
{
 std::unique_ptr< char[] > p( new( std::nothrow ) char[ Room / 2 ] );
 return( p != nullptr );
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

 rlimit saved_nproc , saved_as;
 if( getrlimit( RLIMIT_NPROC , & saved_nproc ) ||
     getrlimit( RLIMIT_AS , & saved_as ) ) {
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
 bool measured = true;
 for( const auto & [ what , change ] : steps ) {
  change();

  for( std::size_t i = 0 ; i < solvers.size() ; ++i ) {
   auto s = solvers[ i ];

   // the address space has room for a few threads only, so that the first
   // ones are created and the others are not
   std::pair< int , double > no_room( Solver::kOK , std::nan( "" ) );
   bool room = false;  // whether the solve with little room is run
   const auto used = address_space();
   if( used ) {
    if( ! set_limit( RLIMIT_AS , used + Room ) ) {
     std::cerr << "test_thread_limit: setrlimit() failed" << std::endl;
     return( 1 );
     }
    if( ( room = has_room() ) )
     try {
      no_room = solve( s );
      }
     catch( const std::bad_alloc & ) {
      room = false;
      }
    if( ! room )
     measured = false;
    setrlimit( RLIMIT_AS , & saved_as );
    }
   else
    measured = false;

   // no thread can be created
   if( ! set_limit( RLIMIT_NPROC , 1 ) ) {
    std::cerr << "test_thread_limit: setrlimit() failed" << std::endl;
    return( 1 );
    }
   if( can_create_thread() )
    enforced = false;
   const auto limited = solve( s );
   setrlimit( RLIMIT_NPROC , & saved_nproc );

   const auto unlimited = solve( s );

   const auto same = [ & ]( const std::pair< int , double > & r ) {
    return( ( r.first == Solver::kOK ) &&
	    ( std::abs( r.second - unlimited.second ) <=
	      1e-6 * ( 1 + std::abs( unlimited.second ) ) ) );
    };
   const bool good = ( unlimited.first == Solver::kOK ) &&
                     same( limited ) &&
                     ( ( ! room ) || same( no_room ) );
   std::cout << what << ", " << names[ i ] << ": with no room "
	     << no_room.first << " " << no_room.second << ", with no thread "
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
 if( ! measured )
  std::cout << "the address space of the process is not known here, or "
               "is not the one that its limit counts: some solves with "
               "little room in it were not run" << std::endl;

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
