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
 *   the bound of the relaxation, hence no true solution; the feasibility
 *   pump with its own columns finds x = 2 , z = 1, of value 20000.0001,
 *   with none it has no variable in the distance;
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
 * - "pump, maximization": the same as the maximization of the opposite;
 *
 * - "general": min 10 - x - 0.9 z , x + z <= 5.5, whose relaxation has
 *   x = 5.5 and value 4.5, and whose rounding x = 6 is infeasible; the
 *   feasibility pump with its reserved columns [see
 *   MILPRelaxationSolver::reserved_slots()] finds x = 5 , z = 0, of value 5,
 *   while without them x, rounded within its bounds, is not in the
 *   distance and the pump finds nothing;
 *
 * - "general, maximization": the same as the maximization of the opposite;
 *
 * - "quadratic row": "general" with w continuous and the row
 *   x + z + w^2 <= 5.7, the objective having + w, which the :MILPSolver of
 *   MILPPar-round-qcp.txt solve; CPXMILPSolver reserves the column of the
 *   quadratic row after the columns of the pump; the pump has to find
 *   an integer point within the row, not necessarily x = 5 , z = 0, as the
 *   solutions of an interior point may lead it elsewhere.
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
 * after the pump; the others are as with the rounding. The source of a
 * true solution [see RelaxationSolver::get_true_solution_source()] is the
 * rounding in a problem whose rounding is feasible, the pump in the
 * others. Each Solver with the pump has to have two rows of the pump per
 * column of the pump plus that of the cutoff, and one column of the pump
 * per general integer variable where said, and none of these without the
 * pump; the other reserved columns are those of the quadratic rows in
 * CPXMILPSolver, none elsewhere. With intIPMFallback
 * (LPCfg-round-pump-ipm.txt) HiGHSMILPSolver has no column of the pump,
 * and its
 * pump finds nothing in "general" and "bound"; with the pump and the
 * cutoffs 5.05 and -5.05 (LPCfg-round-pump-cutoff.txt), which the pump
 * writes as its reserved row, a true solution has to beat them, as that of
 * "general" does, whose other solutions do not. So they are with the pump
 * and the check of the optimality conditions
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
 * Then "general" is solved by the Solver of MILPPar-round.txt with the pump,
 * its own columns and no cutoff while the dynamic integer y >= 0 of cost
 * - 0.8 and the dynamic row y <= 2.5 are added and then removed: the pump
 * finds x = 5 , z = 0 (value 5), x = 5 , z = 0 , y = 2 (value 3.4), the two
 * general integers x and y taking the two columns of the pump of the
 * load, and
 * x = 5 , z = 0 again, the bound being that of the relaxation each time.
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
#include <list>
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
 /// the integer variables of what the pump finds with its own columns, if
 /// the rounding and the pump without them find nothing
 std::vector< double > gpoint = {};
 double gvalue = std::numeric_limits< double >::quiet_NaN();  ///< its value
 int ngen = -1;       ///< the general integer variables, -1 if not checked
 int quadrows = 0;    ///< the quadratic rows
 /// if given, what the pump with its own columns finds may be any point at
 /// which this is true, of any value, gpoint and gvalue giving only one
 std::function< bool( const Vars & ) > any = {};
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
// "general", min 10 - x - 0.9 z , x + z <= 5.5 (the maximization of the
// opposite if max); with quad, w continuous in [ 0 , 10 ], the row is
// x + z + w^2 <= 5.7 (the solution of an interior point, slightly within
// 5.5, would be rounded to 5) and the objective has + w

static AbstractBlock * general( Vars & v , bool max , bool quad )
{
 const double s = max ? -1 : 1;
 auto b = new OwnBlock;
 add_vars( b , v , quad ? 3 : 2 , 2 );
 auto & rows = * new std::vector< FRowConstraint >( 1 );
 if( quad )
  rows[ 0 ].set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
			    { v[ 0 ] , 1 , 0 } , { v[ 1 ] , 1 , 0 } ,
			    { v[ 2 ] , 0 , 1 } } ) );
 else
  rows[ 0 ].set_function( new LinearFunction( LinearFunction::v_coeff_pair{
			    { v[ 0 ] , 1 } , { v[ 1 ] , 1 } } ) );
 rows[ 0 ].set_lhs( - Inf< double >() );
 rows[ 0 ].set_rhs( quad ? 5.7 : 5.5 );
 b->add_static_constraint( rows , "row" );
 owned( b->get_static_constraint_groups() , & rows );
 LinearFunction::v_coeff_pair obj = { { v[ 0 ] , - s } ,
				      { v[ 1 ] , - s * 0.9 } };
 if( quad )
  obj.push_back( { v[ 2 ] , s } );
 set_obj( b , new LinearFunction( std::move( obj ) , s * 10 ) , max );
 return( b );
 }

static double general_value( const Vars & v , double s )
{
 double f = 10 - v[ 0 ]->get_value() - 0.9 * v[ 1 ]->get_value();
 if( v.size() > 2 )
  f += v[ 2 ]->get_value();
 return( s * f );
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
		{} , false , false ,
		std::numeric_limits< double >::quiet_NaN() , { 2 , 1 } ,
		2e4 + 1e-4 , 2 } );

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
		 { 1 , 0 } , false , true , - s * 1.45 , {} ,
		 std::numeric_limits< double >::quiet_NaN() , 0 } );
  }

 // the rounding x = 6 violates the row, and the pump without its
 // columns cannot move x, which is not in the distance; with them it finds
 // x = 5 , z = 0
 for( const bool max : { false , true } ) {
  const double s = max ? -1 : 1;
  c.push_back( { max ? "general, maximization" : "general" , cfg , max ,
		 false , 0 ,
		 [ max ]( Vars & v ) { return( general( v , max , false ) ); } ,
		 [ s ]( const Vars & v ) { return( general_value( v , s ) ); } ,
		 {} , false , false , s * 4.5 , { 5 , 0 } , s * 5 , 2 } );
  }

 c.push_back( { "quadratic row" , "MILPPar-round-qcp.txt" , false , false ,
		0 ,
		[]( Vars & v ) { return( general( v , false , true ) ); } ,
		[]( const Vars & v ) { return( general_value( v , 1 ) ); } ,
		{} , false , false , 4.3 , { 5 , 0 } , 5 , 2 , 1 ,
		[]( const Vars & v ) {
		 const double x = v[ 0 ]->get_value() , z = v[ 1 ]->get_value();
		 const double w = v[ 2 ]->get_value();
		 return( ( x == std::round( x ) ) && ( z == std::round( z ) ) &&
			 ( x + z + w * w <= 5.7 + 1e-6 ) ); } } );

 return( c );
 }

/*--------------------------------------------------------------------------*/
// "dynamic": "general" with a dynamic integer y >= 0 of cost - 0.8 and the
// dynamic row y <= 2.5, both added after the first compute() and removed
// after the second one; each :MILPSolver of MILPPar-round.txt with the pump
// and its own columns, and no cutoff, finds ( 5 , 0 ) of value 5, then
// ( 5 , 0 , 2 ) of value 3.4, the general integer variables x and y taking
// the two columns of the pump of the load, then ( 5 , 0 ) again, with the
// bound of the relaxation each time; false if one does not, the result
// being said

static bool dynamic( void )
{
 const std::string cfg = "MILPPar-round.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
				       Configuration::deserialize( cfg ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , cfg , std::max( there , Block::Index( 1 ) ) );

 Vars v;
 auto b = general( v , false , false );
 auto of = static_cast< LinearFunction * >( static_cast< FRealObjective * >(
					   b->get_objective() )->get_function() );
 auto y = new std::list< ColVariable >();
 b->add_dynamic_variable( *y , "y" );
 owned( b->get_dynamic_variable_groups() , y );
 auto dr = new std::list< FRowConstraint >();
 b->add_dynamic_constraint( *dr , "dr" );
 owned( b->get_dynamic_constraint_groups() , dr );
 bsc->apply( b );
 bsc->clear();

 std::vector< MILPRelaxationSolver * > slv;
 for( auto s : b->get_registered_solvers() ) {
  auto ms = static_cast< MILPRelaxationSolver * >( s );
  if( ( ms->get_int_par( MILPRelaxationSolver::intRoundRelaxation ) == 2 )
      && ( ms->get_num_pump_cols() > 0 ) &&
      ( ms->get_dbl_par( Solver::dblUpCutOff ) == Inf< double >() ) )
   slv.push_back( ms );
  }

 bool ok = true;
 const auto check = [ & ]( const char * what , double value ,
			   double relax , std::vector< double > point ) {
  for( auto s : slv ) {
   std::cout << s->classname() << " (dynamic, " << what << ")";
   const int st = s->compute();
   bool sok = ( st == Solver::kOK ) && s->has_true_var_solution() &&
              ( std::abs( s->get_lb() - relax ) <= 1e-6 ) &&
              ( std::abs( s->get_true_ub() - value ) <= 1e-6 ) &&
              ( s->get_num_pump_cols() == 2 ) &&
              ( s->get_num_pump_rows() == 5 );
   if( sok ) {
    if( ! b->lock( s ) )
     throw( std::runtime_error( "unable to lock the Block" ) );
    s->get_true_var_solution();
    b->unlock( s );
    std::cout << ": relaxation " << s->get_lb() << ", true solution "
	      << s->get_true_ub() << " at (";
    for( std::size_t i = 0 ; i < point.size() ; ++i ) {
     const double xi = i < 2 ? v[ i ]->get_value() : y->back().get_value();
     std::cout << " " << xi;
     sok = sok && ( xi == point[ i ] );
     }
    std::cout << " )";
    }
   else
    std::cout << ": status " << st << ", relaxation " << s->get_lb()
	      << ", true solution " << s->get_true_ub() << ", "
	      << s->get_num_pump_cols() << " columns, "
	      << s->get_num_pump_rows() << " rows of the pump";
   std::cout << ( sok ? " -> OK" : " -> KO" ) << std::endl;
   ok = ok && sok;
   }
  };

 check( "loaded" , 5 , 4.5 , { 5 , 0 } );

 std::list< ColVariable > more( 1 );
 more.front().set_type( ColVariable::kNatural , eNoMod );
 b->add_dynamic_variables( *y , more );
 of->add_variable( & y->back() , -0.8 );
 std::list< FRowConstraint > row( 1 );
 row.front().set_function( new LinearFunction(
		  LinearFunction::v_coeff_pair{ { & y->back() , 1 } } ) );
 row.front().set_lhs( - Inf< double >() );
 row.front().set_rhs( 2.5 );
 b->add_dynamic_constraints( *dr , row );
 check( "y added" , 3.4 , 2.5 , { 5 , 0 , 2 } );

 b->remove_dynamic_constraint( *dr , dr->begin() );
 b->remove_dynamic_variable( *y , y->begin() );
 check( "y removed" , 5 , 4.5 , { 5 , 0 } );

 bsc->apply( b );
 delete bsc;
 delete b;
 return( ok );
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
  if( ( cs.config != "MILPPar-round.txt" ) && ( ! there ) ) {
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
   const double upc = s->get_dbl_par( Solver::dblUpCutOff );
   const double lwc = s->get_dbl_par( Solver::dblLwCutOff );
   const bool cut = ( upc < Inf< double >() ) || ( lwc > - Inf< double >() );
   const bool ipm = ( s->get_int_par( MILPSolver::intIPMFallback ) > 0 );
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
      ipm ? "pump, intIPMFallback" : pump ? "pump" : "rounding" ) + ")";
   bool ok = true;

   // the reserved columns and rows of the pump, which all of these
   // back-ends have but HiGHSMILPSolver with intIPMFallback, and those of
   // CPXMILPSolver, one per quadratic row, which they leave as they are
   const bool own = pump && ( ! relax2 ) && ( ! sep ) &&
                    ( ( ! ipm ) || ( slv->classname() != "HiGHSMILPSolver" ) );
   const int nown = s->get_num_pump_cols();
   if( ( s->get_num_pump_rows() != ( own ? 2 * nown + 1 : 0 ) ) ||
       ( own && ( cs.ngen >= 0 ) && ( nown != cs.ngen ) ) ||
       ( s->get_num_reserved_rows() != s->get_num_pump_rows() ) ||
       ( s->get_num_reserved_cols() != nown +
	 ( slv->classname() == "CPXMILPSolver" ? cs.quadrows : 0 ) ) ) {
    std::cout << what << ": " << nown << " columns, "
	      << s->get_num_pump_rows() << " rows of the pump, "
	      << s->get_num_reserved_cols() << " reserved columns"
	      << std::endl;
    ok = false;
    }
   const bool gen = ( ! cs.feasible ) && own && ( ! std::isnan( cs.gvalue ) );
   const double ev = gen ? cs.gvalue : cs.rounded;
   const auto & ep = gen ? cs.gpoint : cs.point;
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
    const bool beats = cs.max ? ev > lwc : ev < upc;
    const bool expect = ( cs.feasible || ( cs.pumped && pump ) || gen ) &&
                        round && ( ! relax2 ) && ( ! sep ) && beats;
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
     const bool any = gen && cs.any;
     if( any )
      ok = ok && cs.any( v );
     else
      for( std::size_t i = 0 ; i < ep.size() ; ++i )
       ok = ok && ( v[ i ]->get_value() == ep[ i ] );
     ok = ok && ( std::abs( tv - f ) <= 1e-12 * std::max( 1.0 ,
							    std::abs( f ) ) )
             && ( any || ( std::abs( tv - ev ) <= 1e-6 ) )
             && ( cs.max ? tv <= bound : tv >= bound );
     }
    else
     ok = ok && ( ! std::isfinite( tv ) );
    ok = ok && ( has == expect );

    // the relaxation is fractional [see the children below]: a true
    // solution is the rounding if that is feasible, the pump's otherwise
    const int src = s->get_true_solution_source();
    std::cout << ", source " << src;
    ok = ok && ( src == ( ! has ? RelaxationSolver::eNoTrueSolution :
			  cs.feasible ? RelaxationSolver::eRoundedSolution :
			  RelaxationSolver::eHeuristicSolution ) );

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
 if( ! dynamic() )
  ++failures;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_rounding.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
