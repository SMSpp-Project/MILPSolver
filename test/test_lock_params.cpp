/*--------------------------------------------------------------------------*/
/*------------------------ File test_lock_params.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks a few behaviours of the :MILPSolver that no other tester sees:
 *
 * - compute() on a Block that somebody else has locked returns
 *   kBlockLocked, as Solver::compute() prescribes, rather than throwing, and
 *   the next compute() on the Block unlocked solves it (the mutex of the
 *   Solver has been given back);
 *
 * - the exceptions of MILPSolver::write_dual_solution() bear its name, when
 *   intThrowReducedCostException asks for them [see LPCfg-rcexc.txt];
 *
 * - intComputeDuals = 0 leaves the presolve and the propagation of SCIP as
 *   they are, 1 switches them off and 0 again gives them back their
 *   defaults [see LPCfg-duals-on-SCIP.txt and LPCfg-duals-off-SCIP.txt];
 *
 * - intReoptimize is 1 by default, and reoptimization/enable of SCIP is the
 *   same parameter under another name [see MILPCfg-reopt-SCIP.txt];
 *
 * - dblRelAcc does not change OUTER_BICG_TOL of PIPS, the tolerance of its
 *   BiCGStab [see LPCfg-relacc-PIPS.txt];
 *
 * - CPXMILPSolver gives through new_var_solution() the solutions of the
 *   pool of CPLEX other than the incumbent, feasible and the better ones
 *   first, and the next compute() starts again from the incumbent [see
 *   MILPCfg-pool-CPX.txt].
 *
 * A check whose :MILPSolver is not in the build is skipped; if all of them
 * are, the test exits with 77, the status ctest reads as "skipped".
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
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "CDASolver.h"

#include "ThinComputeInterface.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "Solver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------- GLOBALS ----------------------------------*/
/*--------------------------------------------------------------------------*/

static int failures = 0;  ///< the number of failed checks

static int done = 0;      ///< the number of checks that have run

/// the :MILPSolver that solve a linear program, in order of preference
static const std::vector< std::string > LPSolvers = {
 "HiGHSMILPSolver" , "GRBMILPSolver" , "CPXMILPSolver" };

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 ++done;
 std::cout << what << ( ok ? " -> OK" : " -> KO" ) << std::endl;
 if( ! ok )
  ++failures;
 }

/*--------------------------------------------------------------------------*/
/// the first of LPSolvers that the build has, "" if none

static std::string first_LP_Solver( void )
{
 for( auto & name : LPSolvers )
  if( Solver::has_Solver( name ) )
   return( name );
 return( "" );
 }

/*--------------------------------------------------------------------------*/
/// applies to s the ComputeConfig of file fn

static void configure( Solver * s , const std::string & fn )
{
 auto c = Configuration::deserialize( fn );
 auto cc = dynamic_cast< ComputeConfig * >( c );
 if( ! cc ) {
  delete c;
  throw( std::invalid_argument( fn + " is not a ComputeConfig" ) );
  }
 s->set_ComputeConfig( cc );
 delete cc;
 }

/*--------------------------------------------------------------------------*/
/// min sum_i c_i x_i s.t. sum_i a_i x_i <= b, the ColVariable of type t;
/// the Variable, owned by the Block, are returned in x

static AbstractBlock * make_problem( const std::vector< double > & c ,
				     const std::vector< double > & a ,
				     double b , ColVariable::var_type t ,
				     std::vector< ColVariable > * & x )
{
 auto blk = new OwnBlock;
 x = new std::vector< ColVariable >( c.size() );
 for( auto & xi : *x )
  xi.set_type( t , eNoMod );
 blk->add_static_variable( *x , "x" );
 owned( blk->get_static_variable_groups() , x );

 LinearFunction::v_coeff_pair row , obj;
 for( std::size_t i = 0 ; i < c.size() ; ++i ) {
  row.push_back( { & (*x)[ i ] , a[ i ] } );
  obj.push_back( { & (*x)[ i ] , c[ i ] } );
  }
 auto cap = new std::vector< FRowConstraint >( 1 );
 cap->front().set_function( new LinearFunction( std::move( row ) ) );
 cap->front().set_lhs( - Inf< double >() );
 cap->front().set_rhs( b );
 blk->add_static_constraint( *cap , "cap" );
 owned( blk->get_static_constraint_groups() , cap );

 auto o = new FRealObjective( blk , new LinearFunction( std::move( obj ) ) );
 o->set_sense( Objective::eMin , eNoMod );
 blk->set_objective( o , eNoMod );

 return( blk );
 }

/*--------------------------------------------------------------------------*/
/// compute() on a Block locked by somebody else

static void test_lock( void )
{
 const auto name = first_LP_Solver();
 if( name.empty() )
  return;

 std::vector< ColVariable > * x;
 std::unique_ptr< AbstractBlock > blk( make_problem( { -1 } , { 1 } , 5 ,
				       ColVariable::kPosUnitary , x ) );
 auto s = Solver::new_Solver( name );
 blk->register_Solver( s );
 configure( s , "LPCfg-all.txt" );

 static const int other = 0;  // somebody else
 if( ! blk->lock( & other ) )
  throw( std::logic_error( "test_lock: cannot lock the Block" ) );

 int sts = Solver::kError;
 bool thrown = false;
 try {
  sts = s->compute();
  }
 catch( std::exception & ) {
  thrown = true;
  }
 blk->unlock( & other );
 check( ( ! thrown ) && ( sts == Solver::kBlockLocked ) , name +
	", Block locked by somebody else: status " + std::to_string( sts ) +
	( thrown ? " (thrown)" : "" ) );

 sts = s->compute();
 check( ( sts == Solver::kOK ) && ( std::abs( s->get_var_value() + 1 )
				     < 1e-9 ) ,
	name + ", Block unlocked: status " + std::to_string( sts ) );

 blk->unregister_Solver( s );
 delete s;
 }

/*--------------------------------------------------------------------------*/
/// the message of the exception of get_dual_solution(), "" if none

static std::string rc_exception( const std::string & name ,
				 AbstractBlock * blk )
{
 auto s = Solver::new_Solver( name );
 blk->register_Solver( s );
 configure( s , "LPCfg-rcexc.txt" );
 std::string what;
 if( s->compute() == Solver::kOK )
  try {
   dynamic_cast< CDASolver * >( s )->get_dual_solution();
   }
  catch( std::logic_error & e ) {
   what = e.what();
   }
 else
  what = "not solved";
 blk->unregister_Solver( s );
 delete s;
 return( what );
 }

/*--------------------------------------------------------------------------*/
/// the exceptions of write_dual_solution() bear its name

static void test_dual_prefix( void )
{
 const auto name = first_LP_Solver();
 if( name.empty() )
  return;

 static const std::string prfx = "MILPSolver::write_dual_solution: ";

 // x in [ 0 , 1 ] by its type and no OneVarConstraint, at its bound 1
 std::vector< ColVariable > * x;
 std::unique_ptr< AbstractBlock > blk( make_problem( { -1 } , { 1 } , 5 ,
				       ColVariable::kPosUnitary , x ) );
 auto what = rc_exception( name , blk.get() );
 check( ( what.rfind( prfx , 0 ) == 0 ) &&
	( what.find( "has no OneVarConstraint" ) != std::string::npos ) ,
	name + ", bound with no OneVarConstraint: \"" + what + "\"" );

 // x fixed to 2 with no OneVarConstraint
 blk.reset( make_problem( { 1 } , { 1 } , 5 , ColVariable::kContinuous ,
			  x ) );
 x->front().set_value( 2 );
 x->front().is_fixed( true , eNoMod );
 what = rc_exception( name , blk.get() );
 check( ( what.rfind( prfx , 0 ) == 0 ) &&
	( what.find( "OneVarConstraint with both" ) != std::string::npos ) ,
	name + ", fixed with no OneVarConstraint: \"" + what + "\"" );
 }

/*--------------------------------------------------------------------------*/
/// intComputeDuals = 0 changes nothing in SCIP, 1 and then 0 again gives
/// back the defaults

static void test_scip_duals( void )
{
 if( ! Solver::has_Solver( "SCIPMILPSolver" ) )
  return;

 auto s = Solver::new_Solver( "SCIPMILPSolver" );
 const std::vector< std::string > pars = { "propagating/maxrounds" ,
					   "propagating/maxroundsroot" ,
					   "presolving/maxrounds" };
 const auto at_dflt = [ & ]( void ) {
  for( auto & p : pars ) {
   auto idx = s->int_par_str2idx( p );
   if( s->get_int_par( idx ) != s->get_dflt_int_par( idx ) )
    return( false );
   }
  return( true );
  };

 configure( s , "LPCfg-duals-off-SCIP.txt" );
 check( at_dflt() , "SCIPMILPSolver, intComputeDuals 0: SCIP at its "
	"defaults" );

 configure( s , "LPCfg-duals-on-SCIP.txt" );
 check( s->get_int_par( s->int_par_str2idx( "propagating/maxrounds" ) )
	== 0 , "SCIPMILPSolver, intComputeDuals 1: propagation off" );

 configure( s , "LPCfg-duals-off-SCIP.txt" );
 check( at_dflt() , "SCIPMILPSolver, intComputeDuals back to 0: SCIP at "
	"its defaults" );

 delete s;
 }

/*--------------------------------------------------------------------------*/
/// intReoptimize is 1 by default, and reoptimization/enable is the same

static void test_scip_reopt( void )
{
 if( ! Solver::has_Solver( "SCIPMILPSolver" ) )
  return;

 auto s = Solver::new_Solver( "SCIPMILPSolver" );
 const auto par = s->int_par_str2idx( "intReoptimize" );
 const auto alias = s->int_par_str2idx( "reoptimization/enable" );
 check( ( s->int_par_idx2str( par ) == "intReoptimize" ) &&
	( s->get_dflt_int_par( par ) == 1 ) && ( s->get_int_par( par ) == 1 ) &&
	( s->get_dflt_int_par( alias ) == 1 ) &&
	( s->get_int_par( alias ) == 1 ) ,
	"SCIPMILPSolver, intReoptimize 1 by default" );

 configure( s , "MILPCfg-reopt-SCIP.txt" );
 check( ( s->get_int_par( par ) == 0 ) && ( s->get_int_par( alias ) == 0 ) ,
	"SCIPMILPSolver, reoptimization/enable 0 is intReoptimize 0" );

 delete s;
 }

/*--------------------------------------------------------------------------*/
/// dblRelAcc does not touch OUTER_BICG_TOL of PIPS

static void test_pips_relacc( void )
{
 if( ! Solver::has_Solver( "PIPSMILPSolver" ) )
  return;

 auto s = Solver::new_Solver( "PIPSMILPSolver" );
 configure( s , "LPCfg-relacc-PIPS.txt" );
 const double tol = s->get_dbl_par( s->dbl_par_str2idx( "OUTER_BICG_TOL" ) );
 std::ostringstream os;
 os << tol;
 check( tol == 1e-7 , "PIPSMILPSolver, dblRelAcc after OUTER_BICG_TOL: "
	"OUTER_BICG_TOL " + os.str() );
 delete s;
 }

/*--------------------------------------------------------------------------*/
/// the pool of CPLEX through new_var_solution()

static void test_cplex_pool( void )
{
 if( ! Solver::has_Solver( "CPXMILPSolver" ) )
  return;

 // a strongly correlated knapsack, min - p x s.t. w x <= b with p = w + 10
 // and b half the total weight, hard enough for the depth-first search to
 // find several solutions before the optimum
 std::vector< double > p( 30 ) , w( 30 );
 double b = 0;
 for( std::size_t i = 0 ; i < w.size() ; ++i ) {
  w[ i ] = 20 + double( ( i * 37 ) % 41 );
  p[ i ] = w[ i ] + 10;
  b += w[ i ] / 2;
  }
 b = std::floor( b );
 std::vector< double > c( p.size() );
 for( std::size_t i = 0 ; i < p.size() ; ++i )
  c[ i ] = - p[ i ];
 std::vector< ColVariable > * x;
 std::unique_ptr< AbstractBlock > blk( make_problem( c , w , b ,
				       ColVariable::kBinary , x ) );

 auto s = Solver::new_Solver( "CPXMILPSolver" );
 blk->register_Solver( s );
 configure( s , "MILPCfg-pool-CPX.txt" );

 // the value of the solution in the Variable, NaN if it is not feasible
 const auto value = [ & ]( void ) {
  double v = 0 , a = 0;
  for( std::size_t i = 0 ; i < x->size() ; ++i ) {
   const double xi = (*x)[ i ].get_value();
   if( std::min( std::abs( xi ) , std::abs( xi - 1 ) ) > 1e-6 )
    return( std::nan( "" ) );
   v += c[ i ] * xi;
   a += w[ i ] * xi;
   }
  return( a <= b + 1e-6 ? v : std::nan( "" ) );
  };

 int sts = s->compute();
 s->get_var_solution();
 const double best = value();
 check( ( sts == Solver::kOK ) && ( std::abs( best - s->get_var_value() )
				     < 1e-6 ) ,
	"CPXMILPSolver, incumbent: status " + std::to_string( sts ) +
	", value " + std::to_string( best ) );

 int more = 0;
 bool ok = true;
 double last = best;
 while( s->new_var_solution() ) {
  const double announced = s->get_var_value();
  s->get_var_solution();
  const double v = value();
  ok = ok && ( std::abs( v - announced ) < 1e-6 ) &&
       ( v >= last - 1e-6 );
  last = v;
  ++more;
  }
 check( ok && ( more > 0 ) , "CPXMILPSolver, " + std::to_string( more ) +
	" more solutions of the pool, feasible and the better ones first" );

 sts = s->compute();
 s->get_var_solution();
 check( ( sts == Solver::kOK ) && ( std::abs( value() - best ) < 1e-6 ) ,
	"CPXMILPSolver, after a new compute() the incumbent comes first" );

 blk->unregister_Solver( s );
 delete s;
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- MAIN ------------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 try {
  test_lock();
  test_dual_prefix();
  test_scip_duals();
  test_scip_reopt();
  test_pips_relacc();
  test_cplex_pool();
  }
 catch( std::exception & e ) {
  std::cout << "exception: " << e.what() << " -> KO" << std::endl;
  ++failures;
  }

 if( ( ! done ) && ( ! failures ) ) {
  std::cout << "none of the :MILPSolver is in this build, nothing to check"
	    << std::endl;
  return( 77 );
  }

 if( failures )
  std::cout << "Shit happened!!" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_lock_params.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
