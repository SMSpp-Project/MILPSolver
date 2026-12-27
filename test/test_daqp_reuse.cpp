/*--------------------------------------------------------------------------*/
/*------------------------ File test_daqp_reuse.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a DAQPMILPSolver that gives each new problem to the workspace
 * of DAQP already set up [see DAQPMILPSolver::get_setup_counts()] solves it
 * as one that sets DAQP up again. The QP is
 *
 *     min   sum_i ( x_i^2 - 4 x_i )
 *     s.t.  x_0 + x_1 <= 3                          (r_0)
 *           x_2 <= 10                               (r_1)
 *
 * whose optimum ( 1.5 , 1.5 , 2 ) has r_0 in the working set, and it goes
 * through these changes:
 *
 * - none, the first solve, which sets DAQP up;
 * - the dynamic rows x_1 + x_2 <= 3 (d_0, violated, hence entering the
 *   working set) and x_0 - x_2 <= 5 (d_1, inactive) are added;
 * - d_1, outside the working set, is removed;
 * - the coefficient of x_2 in r_1, outside the working set, becomes 2;
 * - the coefficient of x_0 in r_0, in the working set, becomes 2;
 * - the quadratic coefficient of x_2 becomes 2, which changes the Hessian.
 *
 * Both Solver of QPPar-reuse.txt are attached to the QP: the first reuses
 * its workspace, the second (intDAQPWarmStart 0) sets DAQP up at each new
 * problem. After each change the status, the value, the primal values and
 * the duals of the rows of the first have to be those of the second, and
 * the counts that the first logs [see intLogVerb] have to be those of the
 * change: a setup for the first solve and for the new Hessian, a reuse
 * keeping the factorization for the rows added, removed or changed outside
 * the working set, a reuse factorizing it again for the row changed in it,
 * and no workspace set up from scratch because it cannot be reused. The
 * test is skipped (exit status 77) if the build has no DAQPMILPSolver.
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

#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <list>
#include <regex>
#include <sstream>
#include <string>
#include <tuple>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

static constexpr int N = 3;

/// the QP and the parts of it that the test changes or reads
struct Problem {
 AbstractBlock * block;
 std::vector< ColVariable > * x;
 std::vector< FRowConstraint > * rows;
 std::list< FRowConstraint > * dyn;
 DQuadFunction * f;
 };

/*--------------------------------------------------------------------------*/

/// the row sum_j a_j x_j <= rhs, a given as the pairs ( j , a_j )

using Terms = std::vector< std::pair< int , double > >;

static void make_row( Problem & pb , FRowConstraint & row , const Terms & a ,
                      double rhs )
{
 LinearFunction::v_coeff_pair coeffs;
 for( const auto & [ j , aj ] : a )
  coeffs.emplace_back( & ( * pb.x )[ j ] , aj );
 row.set_function( new LinearFunction( std::move( coeffs ) ) , eNoMod );
 row.set_lhs( -Inf< double >() , eNoMod );
 row.set_rhs( rhs , eNoMod );
 }

/*--------------------------------------------------------------------------*/

static Problem make_problem( void )
{
 Problem pb;
 pb.block = new OwnBlock;
 auto b = pb.block;

 pb.x = new std::vector< ColVariable >( N );
 b->add_static_variable( * pb.x , "x" );
 owned( b->get_static_variable_groups() , pb.x );

 pb.rows = new std::vector< FRowConstraint >( 2 );
 make_row( pb , ( * pb.rows )[ 0 ] , { { 0 , 1 } , { 1 , 1 } } , 3 );
 make_row( pb , ( * pb.rows )[ 1 ] , { { 2 , 1 } } , 10 );
 b->add_static_constraint( * pb.rows , "rows" );
 owned( b->get_static_constraint_groups() , pb.rows );

 pb.dyn = new std::list< FRowConstraint >;
 b->add_dynamic_constraint( * pb.dyn , "dyn" );
 owned( b->get_dynamic_constraint_groups() , pb.dyn );

 DQuadFunction::v_coeff_triple terms;
 for( auto & x : * pb.x )
  terms.emplace_back( & x , -4 , 1 );
 pb.f = new DQuadFunction( std::move( terms ) );
 auto o = new FRealObjective( b , pb.f );
 o->set_sense( Objective::eMin , eNoMod );
 b->set_objective( o , eNoMod );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// what a Solver says after a solve: status, value, primal and dual values

struct Outcome {
 int status;
 double value = std::nan( "" );
 std::vector< double > x;
 std::vector< double > duals;
 };

static Outcome solve( Solver * s , const Problem & pb )
{
 Outcome out;
 out.status = s->compute();
 if( out.status != Solver::kOK )
  return( out );

 out.value = s->get_var_value();
 s->get_var_solution();
 for( auto & x : * pb.x )
  out.x.push_back( x.get_value() );

 static_cast< CDASolver * >( s )->get_dual_solution();
 for( auto & r : * pb.rows )
  out.duals.push_back( r.get_dual() );
 for( auto & r : * pb.dyn )
  out.duals.push_back( r.get_dual() );

 return( out );
 }

/*--------------------------------------------------------------------------*/

static bool same( const std::vector< double > & a ,
                  const std::vector< double > & b )
{
 if( a.size() != b.size() )
  return( false );
 for( std::size_t i = 0 ; i < a.size() ; ++i )
  if( std::abs( a[ i ] - b[ i ] ) > 1e-6 * ( 1 + std::abs( a[ i ] ) ) )
   return( false );
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the counts of the last line that DAQPMILPSolver has logged in log: set
// up, reused keeping the factorization, factorizing it again, not reusable

using Counts = std::array< long , 4 >;

static bool last_counts( const std::string & log , Counts & c )
{
 static const std::regex re( "set up ([0-9]+), reused keeping the "
                             "factorization ([0-9]+), factorizing it again "
                             "([0-9]+), updated in place [0-9]+, not "
                             "reusable ([0-9]+)" );
 bool found = false;
 for( std::sregex_iterator it( log.begin() , log.end() , re ) , end ;
      it != end ; ++it ) {
  for( int k = 0 ; k < 4 ; ++k )
   c[ k ] = std::stol( ( * it )[ k + 1 ] );
  found = true;
  }
 return( found );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "QPPar-reuse.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                          Configuration::deserialize( fn ) );
 keep_available_Solvers( bsc , fn , 2 );

 auto pb = make_problem();
 bsc->apply( pb.block );
 bsc->clear();  // kept, clear()-ed, for the final cleanup

 auto & solvers = pb.block->get_registered_solvers();
 auto reuse = solvers.front();
 auto fresh = solvers.back();
 std::ostringstream log;
 reuse->set_log( & log );

 auto & rows = * pb.rows;
 auto & dyn = * pb.dyn;
 auto lf = []( FRowConstraint & r ) {
  return( static_cast< LinearFunction * >( r.get_function() ) );
  };

 // the change, its description and the counts it has to give
 const std::vector< std::tuple< std::string , std::function< void() > ,
                                Counts > > steps = {
  { "first solve" , [](){} , { 1 , 0 , 0 , 0 } } ,
  { "rows added" , [ & ]() {
     std::list< FRowConstraint > nr( 2 );
     make_row( pb , nr.front() , { { 1 , 1 } , { 2 , 1 } } , 3 );
     make_row( pb , nr.back() , { { 0 , 1 } , { 2 , -1 } } , 5 );
     pb.block->add_dynamic_constraints( dyn , nr );
     } , { 0 , 1 , 0 , 0 } } ,
  { "a row outside the working set removed" , [ & ]() {
     pb.block->remove_dynamic_constraint( dyn , std::prev( dyn.end() ) );
     } , { 0 , 1 , 0 , 0 } } ,
  { "a row outside the working set changed" , [ & ]() {
     lf( rows[ 1 ] )->modify_coefficient( 0 , 2 );
     } , { 0 , 1 , 0 , 0 } } ,
  { "a row of the working set changed" , [ & ]() {
     lf( rows[ 0 ] )->modify_coefficient( 0 , 2 );
     } , { 0 , 0 , 1 , 0 } } ,
  { "the Hessian changed" , [ & ]() {
     pb.f->modify_term( 2 , -4 , 2 );
     } , { 1 , 0 , 0 , 0 } }
  };

 bool ok = true;
 for( const auto & [ what , change , expected ] : steps ) {
  change();
  log.str( "" );
  const auto a = solve( reuse , pb );
  const auto b = solve( fresh , pb );

  bool good = ( a.status == Solver::kOK ) && ( b.status == Solver::kOK ) &&
   same( { a.value } , { b.value } ) && same( a.x , b.x ) &&
   same( a.duals , b.duals );
  Counts c{ -1 , -1 , -1 , -1 };
  const bool logged = last_counts( log.str() , c );
  good = good && logged && ( c == expected );

  std::cout << what << ": status " << a.status << " / " << b.status
            << ", value " << a.value << " / " << b.value << ", counts "
            << c[ 0 ] << " " << c[ 1 ] << " " << c[ 2 ] << " " << c[ 3 ]
            << " (expected " << expected[ 0 ] << " " << expected[ 1 ] << " "
            << expected[ 2 ] << " " << expected[ 3 ] << ") -> "
            << ( good ? "OK" : "KO" ) << std::endl;
  ok = ok && good;
  }

 reuse->set_log( nullptr );
 bsc->apply( pb.block );
 delete bsc;
 delete pb.block;

 std::cout << ( ok ? "all tests passed" : "some test failed" ) << std::endl;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_daqp_reuse.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
