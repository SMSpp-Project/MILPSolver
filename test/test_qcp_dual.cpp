/*--------------------------------------------------------------------------*/
/*------------------------- File test_qcp_dual.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the duals that each :MILPSolver of the build able to solve a
 * convex problem with quadratic rows writes in them, and in the linear rows
 * that follow them. The problem is
 *
 *     min  - v + x + y - 2 u - z - 3 t
 *     s.t. v <= 4                        (r0 , linear)
 *          x^2 + y^2 <= 2                (r1 , quadratic , no linear part)
 *          u <= 5                        (r2 , linear)
 *          z + w^2 <= 1                  (r3 , quadratic with a linear part)
 *          -1 <= t <= 3                  (r4 , linear , ranged)
 *
 * with every Variable in [ -10 , 10 ]. Its optimum is v = 4, x = y = -1,
 * u = 5, z = 1, w = 0 and t = 3, of value -26, every row is active there and
 * its multipliers are 1, 1 / 2, 2, 1 and 3, those of the two quadratic rows
 * being what makes the gradient of the objective vanish together with the
 * gradient of the row, e.g., 1 + \mu_1 2 x = 0 at x = -1. The duals have to
 * be these, all with the sign that the Solver gives to r0, whose convention
 * test_dual checks: a dual of r1 or r3 with the wrong value, or a dual of r2
 * or r4 taken from another row (the linear rows of the back-end not being
 * those of the Block when a quadratic row has no linear part) is an error,
 * and so is the range of r4 given to another row, which leaves r4 the
 * equality t = -1.
 *
 * The same is checked with r0 written as v + 0 v^2 <= 4, i.e., with a
 * DQuadFunction whose quadratic part is zero: the row is a linear one of the
 * back-end, while MILPSolver counts it among the quadratic ones [see
 * MILPSolver::get_numquadrows()], and its dual and those of the rows after
 * it must be the same.
 *
 * After each solve the sides of r4 are changed in place to -2 <= t <= 2 and
 * the cost of t to 3: the optimum is then t = -2, on the left-hand side,
 * with the multiplier 3 of the opposite sign and the same value; a slack of
 * the ranged row that the back-end does not find again would lose that side.
 *
 * Then r2 becomes u <= -11, against the bound u >= -10: the problem is
 * infeasible, and a dual direction, if a Solver gives one, must be finite
 * in every row, e.g., not SCIP_INVALID in a quadratic row of SCIP, which
 * has no Farkas value.
 *
 * The problem being feasible before, none of them may have a dual direction
 * there, and asking for it is no error: a back-end whose log is in a file
 * [see strLogFileName] must have written no error there, as CPLEX does when
 * it is asked for a Farkas certificate of a problem with quadratic rows.
 *
 * The :MILPSolver are those of LPPar-qcp.txt that the build has, i.e., the
 * ones that take quadratic rows; one that gives no duals of them is said so
 * and skipped, except CPXMILPSolver and GRBMILPSolver, which have to solve
 * the problem. The test fails if one of them does not, if any gives a
 * wrong dual or a dual direction, or if a log has an error in it; with none
 * of them in the build it exits with 77, which ctest reads as "skipped".
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "CDASolver.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

/// the Variable v , x , y , u , z , w , t and the rows r0 , ... , r4
struct Problem {
 AbstractBlock * block;
 std::vector< ColVariable > * vars;
 std::vector< FRowConstraint > * rows;
 };

static const double XStar[ 7 ] = { 4 , -1 , -1 , 5 , 1 , 0 , 3 };
static const double MuStar[ 5 ] = { 1 , 0.5 , 2 , 1 , 3 };
static constexpr double ValStar = -26;

/*--------------------------------------------------------------------------*/

static Problem make_problem( bool zeroq )
{
 Problem pb;
 pb.block = new OwnBlock;
 pb.vars = new std::vector< ColVariable >( 7 );
 auto & x = * pb.vars;
 for( auto & xi : x )
  xi.set_type( ColVariable::kContinuous );
 pb.block->add_static_variable( x , "x" );
 owned( pb.block->get_static_variable_groups() , pb.vars );

 auto bounds = new std::vector< BoxConstraint >( 7 );
 for( int i = 0 ; i < 7 ; ++i ) {
  ( * bounds )[ i ].set_variable( & x[ i ] );
  ( * bounds )[ i ].set_lhs( -10 );
  ( * bounds )[ i ].set_rhs( 10 );
  }
 pb.block->add_static_constraint( * bounds , "bounds" );
 owned( pb.block->get_static_constraint_groups() , bounds );

 pb.rows = new std::vector< FRowConstraint >( 5 );
 auto & r = * pb.rows;
 auto lin = []( ColVariable * v ) {
  return( new LinearFunction( LinearFunction::v_coeff_pair{ { v , 1.0 } } ) );
  };
 if( zeroq )
  r[ 0 ].set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
		      { & x[ 0 ] , 1.0 , 0.0 } } ) );
 else
  r[ 0 ].set_function( lin( & x[ 0 ] ) );
 r[ 1 ].set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
		     { & x[ 1 ] , 0.0 , 1.0 } , { & x[ 2 ] , 0.0 , 1.0 } } ) );
 r[ 2 ].set_function( lin( & x[ 3 ] ) );
 r[ 3 ].set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
		     { & x[ 4 ] , 1.0 , 0.0 } , { & x[ 5 ] , 0.0 , 1.0 } } ) );
 r[ 4 ].set_function( lin( & x[ 6 ] ) );
 const double rhs[ 5 ] = { 4 , 2 , 5 , 1 , 3 };
 for( int i = 0 ; i < 5 ; ++i ) {
  r[ i ].set_lhs( - Inf< double >() );
  r[ i ].set_rhs( rhs[ i ] );
  }
 r[ 4 ].set_lhs( -1 );
 pb.block->add_static_constraint( r , "rows" );
 owned( pb.block->get_static_constraint_groups() , pb.rows );

 auto of = new FRealObjective( pb.block , new LinearFunction(
  LinearFunction::v_coeff_pair{ { & x[ 0 ] , -1.0 } , { & x[ 1 ] , 1.0 } ,
                                { & x[ 2 ] , 1.0 } , { & x[ 3 ] , -2.0 } ,
                                { & x[ 4 ] , -1.0 } , { & x[ 6 ] , -3.0 } }
  ) );
 of->set_sense( Objective::eMin );
 pb.block->set_objective( of );

 return( pb );
 }

/*--------------------------------------------------------------------------*/

static bool close( double a , double b , double eps )
{
 return( std::abs( a - b ) <= eps * ( 1 + std::abs( b ) ) );
 }

/*--------------------------------------------------------------------------*/
/// solves with the :MILPSolver of \p bsc the problem, with r0 having a
/// zero quadratic part if \p zeroq, and returns the failures

static int run( BlockSolverConfig * bsc ,
		const std::vector< std::string > & names , bool zeroq )
{
 const std::set< std::string > must = { "CPXMILPSolver" , "GRBMILPSolver" };

 int failures = 0;
 auto pb = make_problem( zeroq );
 bsc->apply( pb.block );
 bsc->clear();  // kept, clear()-ed, for the final cleanup

 std::size_t i = 0;
 for( auto s : pb.block->get_registered_solvers() ) {
  const auto & base = names[ i++ ];
  const auto name = base + ( zeroq ? " (r0 with Q = 0)" : "" );
  auto solver = static_cast< CDASolver * >( s );

  int status;
  try {
   status = solver->compute();
   }
  catch( std::exception & ) {
   status = Solver::kError;
   }

  if( ( status != Solver::kOK ) || ( ! solver->has_dual_solution() ) ) {
   if( must.count( base ) ) {
    std::cout << name << ": no optimal solution with duals -> KO"
              << std::endl;
    ++failures;
    }
   else
    std::cout << name << ": does not solve it, skipped" << std::endl;
   continue;
   }

  solver->get_var_solution();
  try {
   solver->get_dual_solution();
   }
  catch( std::exception & e ) {
   std::cout << name << ": " << e.what() << " -> KO" << std::endl;
   ++failures;
   continue;
   }

  bool ok = close( solver->get_var_value() , ValStar , 1e-5 );
  for( int j = 0 ; j < 7 ; ++j )
   if( ! close( ( * pb.vars )[ j ].get_value() , XStar[ j ] , 1e-4 ) )
    ok = false;

  const double sign = ( ( * pb.rows )[ 0 ].get_dual() < 0 ) ? -1 : 1;
  std::cout << name << ": duals";
  for( int j = 0 ; j < 5 ; ++j ) {
   const double d = ( * pb.rows )[ j ].get_dual();
   std::cout << " " << d;
   if( ! close( d , sign * MuStar[ j ] , 1e-4 ) )
    ok = false;
   }
  std::cout << " (" << sign << " times 1 0.5 2 1 3)";

  if( solver->has_dual_direction() ) {
   std::cout << ", a dual direction";
   ok = false;
   }

  std::cout << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;
  }

 // the sides of r4 changed in place to -2 <= t <= 2 and the cost of t to
 // 3: t = -2, on the other side, with the multiplier 3 of the opposite
 // sign, and the same value
 ( * pb.rows )[ 4 ].set_rhs( 2 );
 ( * pb.rows )[ 4 ].set_lhs( -2 );
 static_cast< LinearFunction * >( static_cast< FRealObjective * >(
    pb.block->get_objective() )->get_function() )->modify_coefficient( 5 ,
									3.0 );
 i = 0;
 for( auto s : pb.block->get_registered_solvers() ) {
  const auto & base = names[ i++ ];
  const auto name = base + ( zeroq ? " (r0 with Q = 0)" : "" );
  auto solver = static_cast< CDASolver * >( s );
  int status;
  try {
   status = solver->compute();
   }
  catch( std::exception & ) {
   status = Solver::kError;
   }
  if( ( status != Solver::kOK ) || ( ! solver->has_dual_solution() ) ) {
   if( must.count( base ) ) {
    std::cout << name << ", r4 changed: no optimal solution with duals"
	      << " -> KO" << std::endl;
    ++failures;
    }
   continue;
   }
  solver->get_var_solution();
  solver->get_dual_solution();
  const double sign = ( ( * pb.rows )[ 0 ].get_dual() < 0 ) ? -1 : 1;
  const double t = ( * pb.vars )[ 6 ].get_value();
  const double d = ( * pb.rows )[ 4 ].get_dual();
  const bool ok = close( solver->get_var_value() , ValStar + 3 , 1e-5 ) &&
		  close( t , -2 , 1e-4 ) && close( d , - sign * MuStar[ 4 ] ,
						   1e-4 );
  std::cout << name << ", r4 changed: value " << solver->get_var_value()
	    << " t " << t << " dual " << d << ( ok ? " -> OK" : " -> KO" )
	    << std::endl;
  if( ! ok )
   ++failures;
  }

 // u <= -11 against u >= -10 makes the problem infeasible: a dual
 // direction, if any, must be finite in every row, the quadratic ones
 // included
 ( * pb.rows )[ 2 ].set_rhs( -11 );
 i = 0;
 for( auto s : pb.block->get_registered_solvers() ) {
  const auto & base = names[ i++ ];
  const auto name = base + ( zeroq ? " (r0 with Q = 0)" : "" );
  auto solver = static_cast< CDASolver * >( s );
  int status;
  try {
   status = solver->compute();
   }
  catch( std::exception & ) {
   status = Solver::kError;
   }
  if( ( status != Solver::kInfeasible ) ||
      ( ! solver->has_dual_direction() ) ) {
   std::cout << name << ", infeasible: status " << status
	     << ", no dual direction" << std::endl;
   continue;
   }
  solver->get_dual_direction();
  bool ok = true;
  std::cout << name << ", infeasible: dual direction";
  for( int j = 0 ; j < 5 ; ++j ) {
   const double d = ( * pb.rows )[ j ].get_dual();
   std::cout << " " << d;
   if( ! ( std::abs( d ) < 1e20 ) )
    ok = false;
   }
  std::cout << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;
  }

 bsc->apply( pb.block );
 delete pb.block;
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 auto bsc = dynamic_cast< BlockSolverConfig * >(
		    Configuration::deserialize( "LPPar-qcp.txt" ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 // with none of the :MILPSolver of LPPar-qcp.txt the test has nothing to
 // do, and exits with 77, which ctest reads as "skipped"
 if( bsc && ( ! there ) ) {
  std::cout << "no :MILPSolver in this build" << std::endl;
  return( 77 );
  }
 keep_available_Solvers( bsc , "LPPar-qcp.txt" , there );

 std::vector< std::string > names;
 for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
  names.push_back( bsc->get_SolverName( i ) );

 // the logs of the back-ends that their ComputeConfig put in a file, which
 // they append to: what this run writes is what follows their current end,
 // read once the Solver are gone and the back-ends have written all of it
 std::vector< std::pair< std::string , std::streamoff > > logs;
 for( auto cc : bsc->get_SolverConfigs() )
  if( cc )
   for( const auto & [ par , log ] : cc->str_pars )
    if( ( par == "strLogFileName" ) && ( ! log.empty() ) ) {
     std::ifstream in( log , std::ios::ate );
     logs.emplace_back( log , in ? std::streamoff( in.tellg() ) : 0 );
     }

 int failures = run( bsc , names , false );
 delete bsc;

 // a fresh copy for the problem with r0 of zero quadratic part
 bsc = dynamic_cast< BlockSolverConfig * >(
		    Configuration::deserialize( "LPPar-qcp.txt" ) );
 keep_available_Solvers( bsc , "LPPar-qcp.txt" , there );
 failures += run( bsc , names , true );
 delete bsc;

 // the errors of the back-ends, e.g., those of the queries made after the
 // solve, which the Solver answer without them
 for( const auto & [ log , start ] : logs ) {
  std::ifstream in( log );
  in.seekg( start );
  for( std::string line ; std::getline( in , line ) ; )
   if( line.find( "Error" ) != std::string::npos ) {
    std::cout << log << ": \"" << line << "\" -> KO" << std::endl;
    ++failures;
    }
  in.close();
  std::remove( log.c_str() );
  }

 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_qcp_dual.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
