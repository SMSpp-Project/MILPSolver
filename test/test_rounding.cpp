/*--------------------------------------------------------------------------*/
/*------------------------- File test_rounding.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the rounding of the solution of the relaxation of a
 * MILPRelaxationSolver [see MILPRelaxationSolver::intRoundRelaxation] on
 * small MIPs, x and z integer, y and t continuous, each variable in
 * [ 0 , 10 ] unless said otherwise:
 *
 * - "inequality": min 3 x + 0.25 x^2 + 4 y , 2 x + y >= 3.4, whose
 *   relaxation has x = 1.7, and whose rounding x = 2 is feasible, of value
 *   7;
 *
 * - "equality": the same with 2 x + y = 3.4 and y <= 0.5, where no
 *   rounding of x is feasible;
 *
 * - "maximization": the first one as the maximization of the opposite;
 *
 * - "bounds": min - x - 0.5 y , x + y <= 3 , x <= 1.6, whose relaxation
 *   has x = 1.6, rounded to 1 within the bound of x (2 being infeasible),
 *   of value - 1.7;
 *
 * - "weights": the first one, linear, with x and its Objective 3 x + 5 in
 *   a sub-Block of objective weight 2 and constraints weight 3, i.e., the
 *   row is 6 x + y >= 3.4 and the objective 4 y + 1 + 2 ( 3 x + 5 ), whose
 *   rounding x = 1 has value 17;
 *
 * - "quadratic": a QuadFunction, min 3 x + 0.25 x^2 + 4 y + 0.1 y^2 +
 *   0.1 x y , 2 x + y >= 3.9 , y >= 0.5, rounded to x = 2, of value 9.125;
 *
 * - "branching": min 3 x + 3.1 z + 4 y , 2 x + 2 z + y >= 3.4, solved at
 *   the root (x = 1.7) and at its "down" child x <= 1, whose bound
 *   apply() writes in the solver only, where z = 0.7 is rounded to 1, of
 *   value 6.1;
 *
 * - "bound": min 10^4 x + 10^{-4} z , x >= 1 + 5 10^{-8} , z >= 0.5, whose
 *   rounding x = z = 1 is within the tolerance of the rows but better than
 *   the bound of the relaxation, hence no true solution;
 *
 * - "cone": min t + 3 x , 2 x >= 3.4 , t >= || ( x , w ) || (a
 *   SOConeConstraint) , w = 0, whose rounding x = 2 violates the cone,
 *   hence no true solution;
 *
 * - "pump": min - x - 0.9 z , x + z <= 1.5 , x , z in [ 0 , 1 ], whose
 *   relaxation has z = 0.5 and value - 1.45, and whose rounding z = 1 is
 *   infeasible, while the feasibility pump finds x = 1 , z = 0, of value
 *   - 1;
 *
 * - "pump, maximization": the same as the maximization of the opposite.
 *
 * Each Solver of MILPPar-round.txt (of MILPPar-round-cone.txt, i.e.,
 * MOSEKMILPSolver, for the cone) that is in the factory solves the relaxation
 * of each problem, which has to end kOK, and has to give two children by
 * branch(), since the relaxation does not solve the node. With the rounding
 * (LPCfg-round.txt) a problem whose rounding is feasible has to have a true
 * solution, which get_true_var_solution() writes in the Block, at the point
 * said above and with the value of the objective there, never better than the
 * bound of the node; the other problems have none, and neither have any of
 * them with no rounding (LPCfg-round-off.txt), with intRelaxIntVars 2
 * (LPCfg-round-relax2.txt) and with intCutSepPar (LPCfg-round-sep.txt).
 * With the feasibility pump (LPCfg-round-pump.txt) the problems of the pump
 * have a true solution as well, at the point said above, and the bound of
 * the node after it is that of the relaxation, which has been solved again
 * after the pump; the others are as with the rounding. So they are with
 * the pump and the check of the optimality conditions
 * (LPCfg-round-pump-kkt.txt), which the solves of the pump have to pass,
 * and with the pump while a cost of the Block changes
 * (LPCfg-round-pump-mod.txt): in a problem of the pump, the cost of z
 * becomes - 0.8 (0.8 in the maximization) at the end of the first solve of
 * the pump, and the bound of the node after the pump has to be that of the
 * relaxation with the new cost, - 1.4 (1.4), the Modification being
 * applied to the costs of the Block, not to those of the pump. With the
 * cutoffs 6.5 and -6.5 (LPCfg-round-cutoff.txt) only a rounding that beats
 * them is a true solution, and with no time (LPCfg-round-stop.txt) a solve
 * that does not end kOK has none; a solve that ends kCutOff with the cutoffs,
 * or not kOK with no time, has nothing else to check. A true solution is
 * also asked with get_true_solution() of a Block that the Solver owns, which
 * it has to leave owned, and of one that another entity of the same thread
 * owns, which has to make it throw std::runtime_error and be left to that
 * entity. Once per Solver, branch() is asked while another thread has
 * lock()-ed the Block: it has to wait for the Block to be given back, since
 * it reads the bounds of the variables in the Block under its read lock.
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
#include <atomic>
#include <chrono>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <set>
#include <streambuf>
#include <string>
#include <thread>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ConeConstraint.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPRelaxationSolver.h"

#include "OneVarConstraint.h"

#include "QuadFunction.h"

#include "Solution.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

using Vars = std::vector< ColVariable * >;

/// a problem, and what its rounding gives
struct Case {
 std::string name;
 std::string config;  ///< the BlockSolverConfig of its Solver
 bool max;            ///< whether it is a maximization
 bool feasible;       ///< whether its rounding is a true solution
 double rounded;      ///< the value of the rounding, about
 std::function< AbstractBlock * ( Vars & ) > make;  ///< the Block
 std::function< double( const Vars & ) > value;     ///< the objective
 std::vector< double > point;  ///< the integer variables of the rounding
 bool down;           ///< whether the "down" child of the root is solved
 bool pumped = false;  ///< whether the pump finds the true solution
 double relax = std::numeric_limits< double >::quiet_NaN();  ///< the bound
 };

/*--------------------------------------------------------------------------*/
/// a log that calls f at the end of each MILPSolver::compute(), which it
/// writes with intLogVerb 2, and discards the rest

class SolveHook : public std::streambuf {
 public:
  std::function< void( void ) > f;  ///< called at the end of each solve
  int solves = 0;                   ///< the solves ended so far

 protected:
  int overflow( int c ) override {
   if( c == '\n' ) {
    if( line.find( "MILPSolver::compute: seconds" ) != std::string::npos ) {
     ++solves;
     if( f )
      f();
     }
    line.clear();
    }
   else
    if( c != traits_type::eof() )
     line += char( c );
   return( traits_type::not_eof( c ) );
   }

  std::string line;
 };

/*--------------------------------------------------------------------------*/
// n variables of b, the first ni integer, each in [ 0 , 10 ] but for the
// sides in lo and up

static void add_vars( AbstractBlock * b , Vars & v , int n , int ni ,
		      std::vector< double > lo = {} ,
		      std::vector< double > up = {} )
{
 auto & x = * new std::vector< ColVariable >( n );
 auto & box = * new std::vector< BoxConstraint >( n );
 lo.resize( n , 0 );
 up.resize( n , 10 );
 for( int i = 0 ; i < n ; ++i ) {
  if( i < ni )
   x[ i ].set_type( ColVariable::kInteger , eNoMod );
  box[ i ].set_variable( & x[ i ] );
  box[ i ].set_lhs( lo[ i ] );
  box[ i ].set_rhs( up[ i ] );
  v.push_back( & x[ i ] );
  }
 b->add_static_variable( x , "v" );
 owned( b->get_static_variable_groups() , & x );
 b->add_static_constraint( box , "box" );
 owned( b->get_static_constraint_groups() , & box );
 }

/*--------------------------------------------------------------------------*/
// the row l <= a^T x <= u of b

static void add_row( AbstractBlock * b , LinearFunction::v_coeff_pair && a ,
		     double l , double u )
{
 auto & rows = * new std::vector< FRowConstraint >( 1 );
 rows[ 0 ].set_function( new LinearFunction( std::move( a ) ) );
 rows[ 0 ].set_lhs( l );
 rows[ 0 ].set_rhs( u );
 b->add_static_constraint( rows , "row" );
 owned( b->get_static_constraint_groups() , & rows );
 }

/*--------------------------------------------------------------------------*/
// the Objective of b, whose Function is f

static void set_obj( AbstractBlock * b , Function * f , bool max )
{
 auto obj = new FRealObjective( b , f );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 b->set_objective( obj , eNoMod );
 }

/*--------------------------------------------------------------------------*/
// the first problem, the row an equality and y <= 0.5 if eq, maximizing the
// opposite if max

static AbstractBlock * first( Vars & v , bool eq , bool max )
{
 auto b = new OwnBlock;
 add_vars( b , v , 2 , 1 , {} , { 10 , eq ? 0.5 : 10 } );
 add_row( b , { { v[ 0 ] , 2 } , { v[ 1 ] , 1 } } , 3.4 ,
	  eq ? 3.4 : Inf< double >() );
 const double s = max ? -1 : 1;
 set_obj( b , new DQuadFunction( DQuadFunction::v_coeff_triple{
			    { v[ 0 ] , s * 3 , s * 0.25 } ,
			    { v[ 1 ] , s * 4 , 0 } } ) , max );
 return( b );
 }

static double first_value( const Vars & v , bool max )
{
 const double x = v[ 0 ]->get_value() , y = v[ 1 ]->get_value();
 return( ( max ? -1 : 1 ) * ( 3 * x + 0.25 * x * x + 4 * y ) );
 }

/*--------------------------------------------------------------------------*/

static std::vector< Case > cases( void )
{
 std::vector< Case > c;
 const std::string cfg = "MILPPar-round.txt";

 c.push_back( { "inequality" , cfg , false , true , 7 ,
		[]( Vars & v ) { return( first( v , false , false ) ); } ,
		[]( const Vars & v ) { return( first_value( v , false ) ); } ,
		{ 2 } , false } );

 c.push_back( { "equality" , cfg , false , false , 0 ,
		[]( Vars & v ) { return( first( v , true , false ) ); } ,
		[]( const Vars & v ) { return( first_value( v , false ) ); } ,
		{} , false } );

 c.push_back( { "maximization" , cfg , true , true , -7 ,
		[]( Vars & v ) { return( first( v , false , true ) ); } ,
		[]( const Vars & v ) { return( first_value( v , true ) ); } ,
		{ 2 } , false } );

 c.push_back( { "bounds" , cfg , false , true , -1.7 ,
		[]( Vars & v ) {
		 auto b = new OwnBlock;
		 add_vars( b , v , 2 , 1 , {} , { 1.6 , 10 } );
		 add_row( b , { { v[ 0 ] , 1 } , { v[ 1 ] , 1 } } ,
			  - Inf< double >() , 3 );
		 set_obj( b , new LinearFunction( LinearFunction::v_coeff_pair{
			    { v[ 0 ] , -1 } , { v[ 1 ] , -0.5 } } ) , false );
		 return( b ); } ,
		[]( const Vars & v ) {
		 return( - v[ 0 ]->get_value() -
			 0.5 * v[ 1 ]->get_value() ); } ,
		{ 1 } , false } );

 c.push_back( { "weights" , cfg , false , true , 17 ,
		[]( Vars & v ) {
		 auto b = new OwnBlock;
		 auto sub = new OwnBlock( b );
		 b->add_nested_Block( sub );
		 add_vars( sub , v , 1 , 1 );
		 add_vars( b , v , 1 , 0 );
		 set_obj( sub , new LinearFunction(
			  LinearFunction::v_coeff_pair{ { v[ 0 ] , 3 } } ,
			  5 ) ,
			  false );
		 sub->set_objective_weight( 2 , eNoMod );
		 sub->set_constraints_weight( 3 , eNoMod );
		 add_row( b , { { v[ 0 ] , 2 } , { v[ 1 ] , 1 } } , 3.4 ,
			  Inf< double >() );
		 set_obj( b , new LinearFunction(
			  LinearFunction::v_coeff_pair{ { v[ 1 ] , 4 } } ,
			  1 ) ,
			  false );
		 return( b ); } ,
		[]( const Vars & v ) {
		 return( 4 * v[ 1 ]->get_value() + 1 +
			 2 * ( 3 * v[ 0 ]->get_value() + 5 ) ); } ,
		{ 1 } , false } );

 c.push_back( { "quadratic" , cfg , false , true , 9.125 ,
		[]( Vars & v ) {
		 auto b = new OwnBlock;
		 add_vars( b , v , 2 , 1 , { 0 , 0.5 } );
		 add_row( b , { { v[ 0 ] , 2 } , { v[ 1 ] , 1 } } , 3.9 ,
			  Inf< double >() );
		 set_obj( b , new QuadFunction( QuadFunction::v_coeff_triple{
			   { v[ 0 ] , 3 , 0.25 } , { v[ 1 ] , 4 , 0.1 } } ,
			   QuadFunction::v_off_diag_term{ { 1 , 0 , 0.1 } } ) ,
			  false );
		 return( b ); } ,
		[]( const Vars & v ) {
		 const double x = v[ 0 ]->get_value();
		 const double y = v[ 1 ]->get_value();
		 return( 3 * x + 0.25 * x * x + 4 * y + 0.1 * y * y +
			 0.1 * x * y ); } ,
		{ 2 } , false } );

 c.push_back( { "branching" , cfg , false , true , 6.1 ,
		[]( Vars & v ) {
		 auto b = new OwnBlock;
		 add_vars( b , v , 3 , 2 );
		 add_row( b , { { v[ 0 ] , 2 } , { v[ 1 ] , 2 } ,
				{ v[ 2 ] , 1 } } , 3.4 , Inf< double >() );
		 set_obj( b , new LinearFunction( LinearFunction::v_coeff_pair{
			    { v[ 0 ] , 3 } , { v[ 1 ] , 3.1 } ,
			    { v[ 2 ] , 4 } } ) ,
			  false );
		 return( b ); } ,
		[]( const Vars & v ) {
		 return( 3 * v[ 0 ]->get_value() + 3.1 * v[ 1 ]->get_value() +
			 4 * v[ 2 ]->get_value() ); } ,
		{ 1 , 1 } , true } );

 c.push_back( { "bound" , cfg , false , false , 0 ,
		[]( Vars & v ) {
		 auto b = new OwnBlock;
		 add_vars( b , v , 2 , 2 );
		 add_row( b , { { v[ 0 ] , 1 } } , 1 + 5e-8 ,
			  Inf< double >() );
		 add_row( b , { { v[ 1 ] , 1 } } , 0.5 , Inf< double >() );
		 set_obj( b , new LinearFunction( LinearFunction::v_coeff_pair{
			    { v[ 0 ] , 1e4 } , { v[ 1 ] , 1e-4 } } ) , false );
		 return( b ); } ,
		[]( const Vars & v ) {
		 return( 1e4 * v[ 0 ]->get_value() +
			 1e-4 * v[ 1 ]->get_value() ); } ,
		{} , false } );

 c.push_back( { "cone" , "MILPPar-round-cone.txt" , false , false , 0 ,
		[]( Vars & v ) {
		 auto b = new OwnBlock;
		 add_vars( b , v , 3 , 1 , {} , { 10 , 10 , 0 } );
		 add_row( b , { { v[ 0 ] , 2 } } , 3.4 , Inf< double >() );
		 auto & cone = * new std::vector< SOConeConstraint >( 1 );
		 cone[ 0 ].set_affine_map( { v[ 1 ] , v[ 0 ] , v[ 2 ] } ,
					   { { 0 , 0 , 1 } , { 1 , 1 , 1 } ,
					     { 2 , 2 , 1 } } , 3 , {} ,
					   eNoMod );
		 b->add_static_constraint( cone , "cone" );
		 owned( b->get_static_constraint_groups() , & cone );
		 set_obj( b , new LinearFunction( LinearFunction::v_coeff_pair{
			    { v[ 0 ] , 3 } , { v[ 1 ] , 1 } } ) , false );
		 return( b ); } ,
		[]( const Vars & v ) {
		 return( 3 * v[ 0 ]->get_value() + v[ 1 ]->get_value() ); } ,
		{} , false } );

  // the rounding z = 1 violates the row, the pump finds x = 1 , z = 0
 for( const bool max : { false , true } ) {
  const double s = max ? -1 : 1;
  c.push_back( { max ? "pump, maximization" : "pump" , cfg , max , false ,
		 - s ,
		 [ max , s ]( Vars & v ) {
		  auto b = new OwnBlock;
		  add_vars( b , v , 2 , 2 , {} , { 1 , 1 } );
		  add_row( b , { { v[ 0 ] , 1 } , { v[ 1 ] , 1 } } ,
			   - Inf< double >() , 1.5 );
		  set_obj( b , new LinearFunction(
			    LinearFunction::v_coeff_pair{ { v[ 0 ] , - s } ,
							  { v[ 1 ] , - s * 0.9 } } ) ,
			   max );
		  return( b ); } ,
		 [ s ]( const Vars & v ) {
		  return( - s * ( v[ 0 ]->get_value() +
				  0.9 * v[ 1 ]->get_value() ) ); } ,
		 { 1 , 0 } , false , true , - s * 1.45 } );
  }

 return( c );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 std::cout.precision( 12 );
 int failures = 0;
 bool any = false;
 std::set< std::string > waited;  // the Solver that have waited for a lock
 for( const auto & cs : cases() ) {
  auto bsc = dynamic_cast< BlockSolverConfig * >(
				  Configuration::deserialize( cs.config ) );
  Block::Index there = 0;
  if( bsc )
   for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
    if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
     ++there;
  if( ( cs.name == "cone" ) && ( ! there ) ) {
   std::cout << "no Solver of " << cs.config << ": cone skipped"
	     << std::endl;
   delete bsc;
   continue;
   }
  keep_available_Solvers( bsc , cs.config ,
			  std::max( there , Block::Index( 1 ) ) );
  any = true;

  Vars v;
  auto block = cs.make( v );
  bsc->apply( block );
  bsc->clear();  // the clear()-ed BlockSolverConfig is for the cleanup

  for( auto slv : block->get_registered_solvers() ) {
   auto s = dynamic_cast< MILPRelaxationSolver * >( slv );
   if( ! s ) {
    std::cerr << "Error: " << slv->classname() << " is not a "
              << "MILPRelaxationSolver" << std::endl;
    return( 1 );
    }
   const int round = s->get_int_par(
			    MILPRelaxationSolver::intRoundRelaxation );
   const bool pump = ( round == 2 );
   const bool relax2 = ( s->get_int_par( MILPSolver::intRelaxIntVars ) ==
			 2 );
   const bool sep = s->get_int_par( MILPSolver::intCutSepPar );
   const bool cut = ( s->get_dbl_par( Solver::dblUpCutOff ) == 6.5 );
   const bool stop = ( s->get_dbl_par( Solver::dblMaxTime ) == 0 );
   const bool kkt = ( s->get_dbl_par( MILPSolver::dblKKTTol ) > 0 );

   // in a problem of the pump, the cost of z changes at the end of the
   // first solve of the pump, i.e., of the second one of compute(), if the
   // Solver logs its solves (LPCfg-round-pump-mod.txt), which is read out
   // of its log, since a back-end may give back intLogVerb as the flag of
   // its own log
   const double sg = cs.max ? -1 : 1;
   SolveHook hook;
   std::ostream log( & hook );
   LinearFunction * lf = nullptr;
   Block::Index iz = Inf< Block::Index >();
   if( cs.pumped && pump ) {
    lf = dynamic_cast< LinearFunction * >( static_cast< FRealObjective * >(
				    block->get_objective() )->get_function() );
    iz = lf->is_active( v[ 1 ] );
    hook.f = [ & ] {
     if( hook.solves == 2 )
      lf->modify_coefficient( iz , - sg * 0.8 );
     };
    s->set_log( & log );
    }

   int st = s->compute();
   s->set_log( nullptr );
   const bool change = ( hook.solves > 0 );
   const double relax = change ? - sg * 1.4 : cs.relax;

   const std::string what = slv->classname() + " (" + cs.name + ", " +
    ( ! round ? "no rounding" : relax2 ? "intRelaxIntVars 2" :
      sep ? "intCutSepPar" : cut ? "cutoffs" : stop ? "no time" :
      kkt ? "pump, dblKKTTol" : change ? "pump, cost change" :
      pump ? "pump" : "rounding" ) + ")";
   bool ok = true;
   if( change ) {
    std::cout << what << ": " << hook.solves << " solves" << std::endl;
    ok = ( hook.solves >= 3 );  // the cost has changed during the pump
    }
   if( cs.down && ( st == Solver::kOK ) ) {  // the "down" child of the root
    auto ch = s->branch();
    for( auto c : ch ) {
     auto mc = dynamic_cast< MILPRelaxationChange * >( c );
     if( mc && mc->get_branching() && ( mc->get_branching()->dir == 0 ) )
      s->apply( c );
     delete c;
     }
    st = s->compute();
    }

   std::cout << what << ": status " << st;
   if( st != Solver::kOK ) {
    // only the cutoffs and no time may stop the solve
    const bool may = cut || stop;
    ok = may && ( ! s->has_true_var_solution() );
    std::cout << ( may ? "" : ", not kOK" );
    }
   else {
    const bool has = s->has_true_var_solution();
    const double tv = cs.max ? s->get_true_lb() : s->get_true_ub();
    const double bound = cs.max ? s->get_ub() : s->get_lb();
    std::cout << ", relaxation " << bound << ", true solution "
              << ( has ? "" : "none " ) << tv;
    const bool beats = cs.max ? cs.rounded > -6.5 : cs.rounded < 6.5;
    const bool expect = ( cs.feasible || ( cs.pumped && pump ) ) &&
                        round && ( ! relax2 ) && ( ! sep ) &&
                        ( beats || ( ! cut ) );
    ok = ok && ( std::isnan( relax ) ||
		 ( std::abs( bound - relax ) <= 1e-6 ) );
    if( has ) {
     if( ! block->lock( s ) )
      throw( std::runtime_error( "unable to lock the Block" ) );
     s->get_true_var_solution();

     // get_true_solution() leaves the Block to whoever owns it: to the
     // Solver itself, and to another entity of this thread, which it
     // cannot lock() and which makes it throw std::runtime_error
     delete s->get_true_solution();
     ok = ok && block->is_owned_by( s );
     block->unlock( s );
     int other = 0;
     if( ! block->lock( & other ) )
      throw( std::runtime_error( "unable to lock the Block" ) );
     bool refused = false;
     try {
      delete s->get_true_solution();
      }
     catch( std::runtime_error & ) {
      refused = true;
      }
     catch( std::logic_error & ) { }
     ok = ok && refused && block->is_owned_by( & other );
     if( block->is_owned_by( & other ) )
      block->unlock( & other );
     std::cout << " at (";
     for( auto x : v )
      std::cout << " " << x->get_value();
     std::cout << " )";
     const double f = cs.value( v );
     for( std::size_t i = 0 ; i < cs.point.size() ; ++i )
      ok = ok && ( v[ i ]->get_value() == cs.point[ i ] );
     ok = ok && ( std::abs( tv - f ) <= 1e-12 * std::max( 1.0 ,
							    std::abs( f ) ) )
             && ( std::abs( tv - cs.rounded ) <= 1e-6 )
             && ( cs.max ? tv <= bound : tv >= bound );
     }
    else
     ok = ok && ( ! std::isfinite( tv ) );
    ok = ok && ( has == expect );

    // the rounding does not solve the node; once per Solver, branch() is
    // asked while another thread holds the Block, and has to wait for it
    const bool wait = waited.insert( slv->classname() ).second;
    std::atomic< bool > locked{ false } , released{ false };
    std::thread owner;
    if( wait ) {
     owner = std::thread( [ & ] {
      int mine = 0;
      if( block->lock( & mine ) ) {
       locked = true;
       std::this_thread::sleep_for( std::chrono::milliseconds( 200 ) );
       released = true;
       block->unlock( & mine );
       }
      else
       locked = released = true;
      } );
     while( ! locked )
      std::this_thread::yield();
     }
    auto ch = s->branch();
    if( wait ) {
     const bool after = released;
     owner.join();
     std::cout << ( after ? ", waited for the Block" :
		    ", did not wait for the Block" );
     ok = ok && after;
     }
    std::cout << ", " << ch.size() << " children";
    ok = ok && ( ch.size() == 2 );
    for( auto c : ch )
     delete c;
    }

   if( change )  // the cost of z back, for the next Solver
    lf->modify_coefficient( iz , - sg * 0.9 );

   std::cout << std::endl << what << ( ok ? " -> OK" : " -> KO" )
	     << std::endl;
   if( ! ok )
    ++failures;
   }

  bsc->apply( block );
  delete bsc;
  delete block;
  }

 if( ! any )
  return( 77 );
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_rounding.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
