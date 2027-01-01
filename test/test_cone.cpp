/*--------------------------------------------------------------------------*/
/*--------------------------- File test_cone.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Main for testing the :MILPSolver on a ConeConstraint
 *
 * The program is
 *
 *     min  t  s.t.  x0 + x1 >= 2 ,  || ( x0 , x1 ) ||_2 <= t ,  t >= 0
 *
 * whose optimum is sqrt( 2 ), at x = ( 1 , 1 ), the cone being the
 * SOConeConstraint ( t , x0 , x1 ) in K; it is also solved as the
 * maximization of - t. Every registered :MILPSolver is given the cone in two
 * ways: in a static group, read by load_problem(), and in a dynamic group,
 * added after a first solve without it, which gives 0. A :MILPSolver that
 * takes the cone [see MILPSolver::supports_cone()] must give the optimum and,
 * if it has a dual solution, the dual of the cone with the sign of
 * VectorConeConstraint::set_dual(), i.e., d = - a for the minimization and
 * d = a for the maximization, with the multiplier
 * a = ( 1 , - 1 / sqrt( 2 ) , - 1 / sqrt( 2 ) ) in K^*; then the static cone
 * is relaxed (the optimum going to 0) and enforced again, and the dynamic
 * one is removed and added again, in each case the optimum being checked.
 * A :MILPSolver that does not take the cone must throw
 * std::invalid_argument saying so, when the Solver is registered in the
 * first case and when compute() is called in the second, and must still be
 * usable afterwards. Then q ( x0^2 + x1^2 ) is added to the Objective
 * [see solve_quadratic()], which MOSEK takes together with the cone only
 * as one more cone of its own. Then each other cone is given in a program
 * of its own [see solve_kind()], whose optimal value is known; last, an
 * infeasible program is given, as a minimization and as a maximization,
 * whose certificates must have opposite signs [see solve_infeasible()].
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
#include <stdexcept>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ConeConstraint.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the :MILPSolver to try, each skipped if it is not in the Solver factory

static const std::vector< std::string > SolverNames =
 { "CPXMILPSolver" , "GRBMILPSolver" , "MOSEKMILPSolver" , "SCIPMILPSolver" ,
   "HiGHSMILPSolver" , "DAQPMILPSolver" , "QPOASESMILPSolver" ,
   "ClarabelMILPSolver" , "ProxQPMILPSolver" , "PIQPMILPSolver" ,
   "OSQPMILPSolver" , "HPIPMMILPSolver" , "PDHCGMILPSolver" };

/// the tolerance of every comparison

static constexpr double Eps = 1e-6;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// whether \p e is the refusal of the cone by \p solver_name

static bool is_refusal( const std::invalid_argument & e ,
			const std::string & solver_name )
{
 const std::string what = e.what();
 return( what.find( solver_name + " does not support the second-order cone"
		    ) != std::string::npos );
 }

/*--------------------------------------------------------------------------*/
/// checks the solution of the program of the file comment
/** \p max tells that the program is the maximization of - t, \p cone is
 * nullptr if the cone is not there or relaxed. */

static bool check_optimum( CDASolver * solver , const ColVariable * x ,
			   const ColVariable & t , bool max ,
			   const SOConeConstraint * cone , double opt )
{
 bool ok = true;
 solver->get_var_solution();
 if( std::abs( solver->get_var_value() - opt ) >
     Eps * std::max( 1.0 , std::abs( opt ) ) ) {
  std::cout << "value " << solver->get_var_value() << " != " << opt << " ";
  ok = false;
  }
 if( ! cone )
  return( ok );
 const double x0 = x[ 0 ].get_value();
 const double x1 = x[ 1 ].get_value();
 if( ( x0 + x1 < 2 - Eps ) ||
     ( std::sqrt( x0 * x0 + x1 * x1 ) > t.get_value() + Eps ) ) {
  std::cout << "( " << x0 << " , " << x1 << " , " << t.get_value()
	    << " ) infeasible ";
  ok = false;
  }

 if( solver->has_dual_solution() ) {
  solver->get_dual_solution();
  const auto & d = cone->get_dual();
  const double s = max ? 1 : -1;
  const double h = 1 / std::sqrt( 2.0 );
  const double a[ 3 ] = { 1 , - h , - h };
  if( d.size() != 3 ) {
   std::cout << "cone dual of size " << d.size() << " ";
   ok = false;
   }
  else
   for( int i = 0 ; i < 3 ; ++i )
    if( std::abs( d[ i ] - s * a[ i ] ) > 1e-4 ) {
     std::cout << "cone dual " << i << " " << d[ i ] << " != " << s * a[ i ]
	       << " ";
     ok = false;
     }
  }
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// solves and checks the program, saying \p what if it is not solved
/** The optimal value is that of the file comment, or \p opt if given. */

static bool solve_and_check( CDASolver * solver , const ColVariable * x ,
			     const ColVariable & t , bool max ,
			     const SOConeConstraint * cone ,
			     const char * what , double opt = NAN )
{
 if( solver->compute( false ) != Solver::kOK ) {
  std::cout << "not solved " << what << " ";
  return( false );
  }
 if( std::isnan( opt ) )
  opt = ( cone ? std::sqrt( 2.0 ) : 0 ) * ( max ? -1 : 1 );
 return( check_optimum( solver , x , t , max , cone , opt ) );
 }

/*--------------------------------------------------------------------------*/
/// solves the program with the cone in a static or in a dynamic group

static bool solve( bool dynamic , bool max , const std::string & solver_name )
{
 // whether the Solver takes the cone, asked to one out of the factory
 SOConeConstraint probe;
 auto ps = static_cast< MILPSolver * >( Solver::new_Solver( solver_name ) );
 const bool takes = ps->supports_cone( probe );
 delete ps;

 auto ab = new OwnBlock();

 // x0 , x1 , t
 auto v = new std::vector< ColVariable >( 3 );
 ab->add_static_variable( *v , "x" );
 owned( ab->get_static_variable_groups() , v );
 ColVariable * x = v->data();
 ColVariable & t = ( *v )[ 2 ];
 t.set_type( ColVariable::kNonNegative , eNoMod );

 auto r = new std::vector< FRowConstraint >( 1 );
 ( *r )[ 0 ].set_function( new LinearFunction(
  { std::make_pair( & x[ 0 ] , 1.0 ) , std::make_pair( & x[ 1 ] , 1.0 ) } ) ,
			   eNoMod );
 ( *r )[ 0 ].set_lhs( 2 , eNoMod );
 ( *r )[ 0 ].set_rhs( Inf< double >() , eNoMod );
 ab->add_static_constraint( *r , "r" );
 owned( ab->get_static_constraint_groups() , r );

 // the cone ( t , x0 , x1 ), in a static group or in an empty dynamic one
 auto set_cone = [ & ]( SOConeConstraint & c ) {
  c.set_affine_map( { & t , & x[ 0 ] , & x[ 1 ] } ,
		    { { 0 , 0 , 1 } , { 1 , 1 , 1 } , { 2 , 2 , 1 } } , 3 ,
		    {} , eNoMod );
  };
 std::list< SOConeConstraint > * dyn = nullptr;
 SOConeConstraint * st = nullptr;
 if( dynamic ) {
  dyn = new std::list< SOConeConstraint >();
  ab->add_dynamic_constraint( *dyn , "cone" );
  owned( ab->get_dynamic_constraint_groups() , dyn );
  }
 else {
  auto sv = new std::vector< SOConeConstraint >( 1 );
  st = & sv->front();
  set_cone( *st );
  ab->add_static_constraint( *sv , "cone" );
  owned( ab->get_static_constraint_groups() , sv );
  }

 auto obj = new FRealObjective( ab , new LinearFunction(
			     { std::make_pair( & t , max ? -1.0 : 1.0 ) } ) );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 ab->set_objective( obj , eNoMod );

 std::cout << solver_name << ", " << ( dynamic ? "dynamic" : "static" )
	   << ( max ? ", max" : ", min" ) << ": ";
 bool ok = true;

 auto bsc = new BlockSolverConfig( 1 );
 bsc->add_ComputeConfig( std::string( solver_name ) , nullptr );
 bool refused = false;
 try {
  bsc->apply( ab );
  }
 catch( const std::invalid_argument & e ) {
  refused = true;
  if( takes || dynamic || ( ! is_refusal( e , solver_name ) ) ) {
   std::cout << "unexpected " << e.what() << " ";
   ok = false;
   }
  }

 if( ( ! refused ) && ( ! dynamic ) ) {
  auto solver = static_cast< CDASolver * >(
				     ab->get_registered_solvers().front() );
  if( ! takes ) {
   std::cout << "the cone was not refused ";
   ok = false;
   }
  else {
   ok = solve_and_check( solver , x , t , max , st , "" ) && ok;
   st->relax( true );
   ok = solve_and_check( solver , x , t , max , nullptr , "relaxed" ) && ok;
   st->relax( false );
   ok = solve_and_check( solver , x , t , max , st , "enforced" ) && ok;
   }
  }

 if( ( ! refused ) && dynamic ) {
  auto solver = static_cast< CDASolver * >(
				     ab->get_registered_solvers().front() );
  // without the cone, t = 0
  ok = solve_and_check( solver , x , t , max , nullptr , "without the cone" )
       && ok;

  std::list< SOConeConstraint > more( 1 );
  set_cone( more.front() );
  ab->add_dynamic_constraints( *dyn , more );

  try {
   if( ! takes ) {
    solver->compute( false );
    std::cout << "the added cone was not refused ";
    ok = false;
    }
   else {
    ok = solve_and_check( solver , x , t , max , & dyn->front() ,
			  "with the cone" ) && ok;
    // removed, the slot is freed, and added again, the slot is reused
    ab->remove_dynamic_constraint( *dyn , dyn->begin() );
    ok = solve_and_check( solver , x , t , max , nullptr ,
			  "with the cone removed" ) && ok;
    std::list< SOConeConstraint > again( 1 );
    set_cone( again.front() );
    ab->add_dynamic_constraints( *dyn , again );
    ok = solve_and_check( solver , x , t , max , & dyn->front() ,
			  "with the cone added again" ) && ok;
    }
   }
  catch( const std::invalid_argument & e ) {
   if( takes || ( ! is_refusal( e , solver_name ) ) ) {
    std::cout << "unexpected " << e.what() << " ";
    ok = false;
    }
   }
  }

 std::cout << ( ok ? "-> OK" : "-> Error" ) << std::endl;

 bsc->clear();
 bsc->apply( ab );
 delete bsc;
 delete ab;

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// solves the program with q ( x0^2 + x1^2 ) added to the Objective
/** The cone is in a static group, and the optimum is at the same point,
 * with value 2 q + sqrt( 2 ) and the same dual of the cone; q is 1, then 2
 * and 1e4, changed in the Objective (the last one moving the balance of the
 * cone of MOSEK [see MOSEKMILPSolver::scale_tau()]), then -1, which makes
 * the Objective nonconvex and must not give kOK. A :MILPSolver that does
 * not take the cone must refuse it, as in solve(). */

static bool solve_quadratic( bool max , const std::string & solver_name )
{
 SOConeConstraint probe;
 auto ps = static_cast< MILPSolver * >( Solver::new_Solver( solver_name ) );
 const bool takes = ps->supports_cone( probe );
 delete ps;

 auto ab = new OwnBlock();
 auto v = new std::vector< ColVariable >( 3 );
 ab->add_static_variable( *v , "x" );
 owned( ab->get_static_variable_groups() , v );
 ColVariable * x = v->data();
 ColVariable & t = ( *v )[ 2 ];
 t.set_type( ColVariable::kNonNegative , eNoMod );

 auto r = new std::vector< FRowConstraint >( 1 );
 ( *r )[ 0 ].set_function( new LinearFunction(
  { std::make_pair( & x[ 0 ] , 1.0 ) , std::make_pair( & x[ 1 ] , 1.0 ) } ) ,
			   eNoMod );
 ( *r )[ 0 ].set_lhs( 2 , eNoMod );
 ( *r )[ 0 ].set_rhs( Inf< double >() , eNoMod );
 ab->add_static_constraint( *r , "r" );
 owned( ab->get_static_constraint_groups() , r );

 auto sv = new std::vector< SOConeConstraint >( 1 );
 SOConeConstraint * cone = & sv->front();
 cone->set_affine_map( { & t , & x[ 0 ] , & x[ 1 ] } ,
		       { { 0 , 0 , 1 } , { 1 , 1 , 1 } , { 2 , 2 , 1 } } , 3 ,
		       {} , eNoMod );
 ab->add_static_constraint( *sv , "cone" );
 owned( ab->get_static_constraint_groups() , sv );

 // the maximization has the Objective negated
 const double s = max ? -1 : 1;
 auto f = new DQuadFunction( { { & x[ 0 ] , 0.0 , s } ,
			       { & x[ 1 ] , 0.0 , s } , { & t , s , 0.0 } } );
 auto obj = new FRealObjective( ab , f );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 ab->set_objective( obj , eNoMod );

 std::cout << solver_name << ", quadratic" << ( max ? ", max" : ", min" )
	   << ": ";
 bool ok = true;

 auto bsc = new BlockSolverConfig( 1 );
 bsc->add_ComputeConfig( std::string( solver_name ) , nullptr );
 bool refused = false;
 try {
  bsc->apply( ab );
  }
 catch( const std::invalid_argument & e ) {
  refused = true;
  if( takes || ( ! is_refusal( e , solver_name ) ) ) {
   std::cout << "unexpected " << e.what() << " ";
   ok = false;
   }
  }

 if( ( ! refused ) && ( ! takes ) ) {
  std::cout << "the cone was not refused ";
  ok = false;
  }

 if( ( ! refused ) && takes ) {
  auto solver = static_cast< CDASolver * >(
				     ab->get_registered_solvers().front() );
  const double sq2 = std::sqrt( 2.0 );
  ok = solve_and_check( solver , x , t , max , cone , "with q = 1" ,
			s * ( 2 + sq2 ) ) && ok;
  for( Index i = 0 ; i < 2 ; ++i )
   f->modify_term( i , 0 , 2 * s );
  ok = solve_and_check( solver , x , t , max , cone , "with q = 2" ,
			s * ( 4 + sq2 ) ) && ok;
  for( Index i = 0 ; i < 2 ; ++i )
   f->modify_term( i , 0 , 1e4 * s );
  ok = solve_and_check( solver , x , t , max , cone , "with q = 1e4" ,
			s * ( 2e4 + sq2 ) ) && ok;
  for( Index i = 0 ; i < 2 ; ++i )
   f->modify_term( i , 0 , - s );
  if( solver->compute( false ) == Solver::kOK ) {
   std::cout << "a nonconvex Objective solved ";
   ok = false;
   }
  }

 std::cout << ( ok ? "-> OK" : "-> Error" ) << std::endl;

 bsc->clear();
 bsc->apply( ab );
 delete bsc;
 delete ab;

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// solves an infeasible program with the cone
/** The program is that of the file comment with t <= 1 too, which makes it
 * infeasible, since || ( x0 , x1 ) || >= sqrt( 2 ) on x0 + x1 >= 2. A
 * :MILPSolver that takes the cone must say so and give a dual direction
 * with a dual of the cone, if it has one.
 *
 * The program is solved as min t and as max - t. The certificate does not
 * depend on the Objective, and it is written in the convention of the
 * sense as a dual solution is [see MILPSolver::write_dual_solution()]:
 * the duals of the rows and of the cone in the direction of the
 * maximization must then have the sign opposite to those of the
 * minimization, and the value the solver gives for it, where it gives
 * one, must be positive in both. */

static bool solve_infeasible( const std::string & solver_name )
{
 SOConeConstraint probe;
 auto ps = static_cast< MILPSolver * >( Solver::new_Solver( solver_name ) );
 const bool takes = ps->supports_cone( probe );
 delete ps;
 if( ! takes )  // the refusal is checked by solve()
  return( true );

 auto sgn = []( double v ) {
  return( v > 1e-9 ? 1 : ( v < -1e-9 ? -1 : 0 ) );
  };

 bool ok = true;
 // the signs of the duals of the two rows and of the cone in the direction
 // of each sense, empty if it gives none
 std::vector< int > signs[ 2 ];

 for( int max = 0 ; max < 2 ; ++max ) {
  auto ab = new OwnBlock();
  auto v = new std::vector< ColVariable >( 3 );
  ab->add_static_variable( *v , "x" );
  owned( ab->get_static_variable_groups() , v );
  ColVariable * x = v->data();
  ColVariable & t = ( *v )[ 2 ];
  t.set_type( ColVariable::kNonNegative , eNoMod );

  auto r = new std::vector< FRowConstraint >( 2 );
  ( *r )[ 0 ].set_function( new LinearFunction(
   { std::make_pair( & x[ 0 ] , 1.0 ) , std::make_pair( & x[ 1 ] , 1.0 ) } ) ,
			    eNoMod );
  ( *r )[ 0 ].set_lhs( 2 , eNoMod );
  ( *r )[ 0 ].set_rhs( Inf< double >() , eNoMod );
  ( *r )[ 1 ].set_function( new LinearFunction(
				  { std::make_pair( & t , 1.0 ) } ) , eNoMod );
  ( *r )[ 1 ].set_lhs( - Inf< double >() , eNoMod );
  ( *r )[ 1 ].set_rhs( 1 , eNoMod );
  ab->add_static_constraint( *r , "r" );
  owned( ab->get_static_constraint_groups() , r );

  auto sv = new std::vector< SOConeConstraint >( 1 );
  SOConeConstraint * cone = & sv->front();
  cone->set_affine_map( { & t , & x[ 0 ] , & x[ 1 ] } ,
			{ { 0 , 0 , 1 } , { 1 , 1 , 1 } , { 2 , 2 , 1 } } , 3 ,
			{} , eNoMod );
  ab->add_static_constraint( *sv , "cone" );
  owned( ab->get_static_constraint_groups() , sv );

  auto obj = new FRealObjective( ab , new LinearFunction(
			{ std::make_pair( & t , max ? -1.0 : 1.0 ) } ) );
  obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
  ab->set_objective( obj , eNoMod );

  std::cout << solver_name << ", infeasible" << ( max ? ", max: " : ": " );
  bool okk = true;
  auto bsc = new BlockSolverConfig( 1 );
  bsc->add_ComputeConfig( std::string( solver_name ) , nullptr );
  bsc->apply( ab );
  auto solver = static_cast< CDASolver * >(
				      ab->get_registered_solvers().front() );
  const auto sts = solver->compute( false );
  if( sts != Solver::kInfeasible ) {
   std::cout << "status " << sts << " ";
   okk = false;
   }
  else
   if( solver->has_dual_direction() ) {
    solver->get_dual_direction();
    const auto & cd = cone->get_dual();
    if( cd.size() != 3 ) {
     std::cout << "no dual of the cone in the dual direction ";
     okk = false;
     }
    else {
     signs[ max ] = { sgn( ( *r )[ 0 ].get_dual() ) ,
		      sgn( ( *r )[ 1 ].get_dual() ) ,
		      sgn( cd[ 0 ] ) , sgn( cd[ 1 ] ) , sgn( cd[ 2 ] ) };
     std::cout << "duals ( " << ( *r )[ 0 ].get_dual() << " , "
	       << ( *r )[ 1 ].get_dual() << " ) , cone ( " << cd[ 0 ]
	       << " , " << cd[ 1 ] << " , " << cd[ 2 ] << " ) ";
     }
    if( solver->has_dual_direction_value() ) {
     const auto val = solver->get_dual_direction_value();
     std::cout << "value " << val << " ";
     if( val <= 1e-9 ) {
      std::cout << "not positive ";
      okk = false;
      }
     }
    }

  if( max && okk && ( ! signs[ 0 ].empty() ) && ( ! signs[ 1 ].empty() ) )
   for( std::size_t i = 0 ; i < signs[ 0 ].size() ; ++i )
    if( signs[ 1 ][ i ] != - signs[ 0 ][ i ] ) {
     std::cout << "not the opposite sign of the minimization ";
     okk = false;
     break;
     }

  std::cout << ( okk ? "-> OK" : "-> Error" ) << std::endl;
  ok &= okk;

  bsc->clear();
  bsc->apply( ab );
  delete bsc;
  delete ab;
  }

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// the programs of solve_kind()

enum Kind { eRotated = 0 , eExp , ePower , ePower4 , ePowerAlpha };

static const char * const KindNames[] =
 { "rotated" , "exponential" , "power" , "power of dimension 4" ,
   "power with alpha 0.3" };

/*--------------------------------------------------------------------------*/
/// solves a program with a cone of another kind than the second-order one
/** With x0 , x1 >= 0, the programs are min x0 + x1 s.t.
 *
 * - ( x0 , x1 , 1 ) in the rotated cone, i.e., 2 x0 x1 >= 1, whose optimum
 *   is sqrt( 2 );
 *
 * - ( x0 , 1 , x1 ) in the exponential cone, i.e., x0 >= e^{x1}, with
 *   x1 >= 1 too, whose optimum is e + 1;
 *
 * - ( x0 , x1 , 1 ) in the power cone with alpha = 1/2, i.e.,
 *   sqrt( x0 x1 ) >= 1, whose optimum is 2, and the same with
 *   ( x0 , x1 , 1 , 0 ) in the one of dimension 4;
 *
 * - ( x0 , x1 , 1 ) in the power cone with alpha = 0.3, whose optimum is
 *   0.3^{-0.3} 0.7^{-0.7}.
 *
 * The cone is the affine map of the two Variable, g giving the constants;
 * the point found must be in the cone, and the solution must pass the check
 * of the optimality conditions [see MILPSolver::dblKKTTol] when solved
 * again with it. */

static bool solve_kind( Kind kind , const std::string & solver_name )
{
 auto ab = new OwnBlock();
 auto v = new std::vector< ColVariable >( 2 );
 ab->add_static_variable( *v , "x" );
 owned( ab->get_static_variable_groups() , v );
 ColVariable * x = v->data();
 for( int i = 0 ; i < 2 ; ++i )
  x[ i ].set_type( ColVariable::kNonNegative , eNoMod );

 ConeConstraint * cone = nullptr;
 double opt = 0;
 switch( kind ) {
  case( eRotated ): {
   auto c = new std::vector< RotatedSOConeConstraint >( 1 );
   c->front().set_affine_map( { & x[ 0 ] , & x[ 1 ] } ,
			      { { 0 , 0 , 1 } , { 1 , 1 , 1 } } , 3 ,
			      { 0 , 0 , 1 } , eNoMod );
   ab->add_static_constraint( *c , "cone" );
   owned( ab->get_static_constraint_groups() , c );
   cone = & c->front();
   opt = std::sqrt( 2.0 );
   break;
   }
  case( eExp ): {
   auto c = new std::vector< ExponentialConeConstraint >( 1 );
   c->front().set_affine_map( { & x[ 0 ] , & x[ 1 ] } ,
			      { { 0 , 0 , 1 } , { 2 , 1 , 1 } } , 3 ,
			      { 0 , 1 , 0 } , eNoMod );
   ab->add_static_constraint( *c , "cone" );
   owned( ab->get_static_constraint_groups() , c );
   cone = & c->front();
   auto lb = new std::vector< FRowConstraint >( 1 );
   lb->front().set_function( new LinearFunction(
			      { std::make_pair( & x[ 1 ] , 1.0 ) } ) , eNoMod );
   lb->front().set_lhs( 1 , eNoMod );
   lb->front().set_rhs( Inf< double >() , eNoMod );
   ab->add_static_constraint( *lb , "lb" );
   owned( ab->get_static_constraint_groups() , lb );
   opt = std::exp( 1.0 ) + 1;
   break;
   }
  default: {
   const double alpha = ( kind == ePowerAlpha ) ? 0.3 : 0.5;
   const int k = ( kind == ePower4 ) ? 4 : 3;
   auto c = new std::vector< PowerConeConstraint >( 1 );
   c->front().set_alpha( alpha , eNoMod );
   ConeConstraint::v_value_type g( k , 0 );
   g[ 2 ] = 1;
   c->front().set_affine_map( { & x[ 0 ] , & x[ 1 ] } ,
			      { { 0 , 0 , 1 } , { 1 , 1 , 1 } } , k ,
			      std::move( g ) , eNoMod );
   ab->add_static_constraint( *c , "cone" );
   owned( ab->get_static_constraint_groups() , c );
   cone = & c->front();
   opt = std::pow( alpha , - alpha ) * std::pow( 1 - alpha , alpha - 1 );
   }
  }

 auto obj = new FRealObjective( ab , new LinearFunction(
  { std::make_pair( & x[ 0 ] , 1.0 ) , std::make_pair( & x[ 1 ] , 1.0 ) } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 ab->set_objective( obj , eNoMod );

 std::cout << solver_name << ", " << KindNames[ kind ] << ": ";
 auto ps = static_cast< MILPSolver * >( Solver::new_Solver( solver_name ) );
 const bool takes = ps->supports_cone( *cone );
 delete ps;
 bool ok = true;

 auto bsc = new BlockSolverConfig( 1 );
 bsc->add_ComputeConfig( std::string( solver_name ) , nullptr );
 bool refused = false;
 try {
  bsc->apply( ab );
  }
 catch( const std::invalid_argument & e ) {
  refused = true;
  if( takes || ( std::string( e.what() ).find( solver_name +
	" does not support the " + cone->cone_name() ) == std::string::npos ) ) {
   std::cout << "unexpected " << e.what() << " ";
   ok = false;
   }
  }

 if( ( ! refused ) && ( ! takes ) ) {
  std::cout << "the cone was not refused ";
  ok = false;
  }

 if( ( ! refused ) && takes ) {
  auto solver = static_cast< CDASolver * >(
				     ab->get_registered_solvers().front() );
  if( solver->compute( false ) != Solver::kOK ) {
   std::cout << "not solved ";
   ok = false;
   }
  else {
   solver->get_var_solution();
   if( std::abs( solver->get_var_value() - opt ) > 1e-5 ) {
    std::cout << "value " << solver->get_var_value() << " != " << opt
	      << " ";
    ok = false;
    }
   cone->compute();
   if( cone->rel_viol() > 1e-6 ) {
    std::cout << "( " << x[ 0 ].get_value() << " , " << x[ 1 ].get_value()
	      << " ) out of the cone by " << cone->rel_viol() << " ";
    ok = false;
    }
   solver->set_par( MILPSolver::dblKKTTol , 1e-5 );
   if( solver->compute( false ) != Solver::kOK ) {
    const auto & res = static_cast< MILPSolver * >( solver
						    )->get_kkt_residuals();
    std::cout << "fails the check of the optimality conditions ( "
	      << res[ 0 ] << " , " << res[ 1 ] << " , " << res[ 2 ] << " ) ";
    ok = false;
    }
   }
  }

 std::cout << ( ok ? "-> OK" : "-> Error" ) << std::endl;

 bsc->clear();
 bsc->apply( ab );
 delete bsc;
 delete ab;

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 bool all_passed = true;
 bool any_solver = false;

 for( const auto & name : SolverNames ) {
  // skip the :MILPSolver that are not in the build
  if( ! Solver::has_Solver( name ) )
   continue;
  any_solver = true;

  for( bool dynamic : { false , true } )
   for( bool max : { false , true } )
    if( ! solve( dynamic , max , name ) )
     all_passed = false;

  for( bool max : { false , true } )
   if( ! solve_quadratic( max , name ) )
    all_passed = false;

  for( int kind = eRotated ; kind <= ePowerAlpha ; ++kind )
   if( ! solve_kind( Kind( kind ) , name ) )
    all_passed = false;

  if( ! solve_infeasible( name ) )
   all_passed = false;
  }

 if( ! any_solver ) {
  std::cout << "no :MILPSolver in this build, nothing to check" << std::endl;
  return( 0 );
  }

 if( all_passed )
  std::cout << "All tests passed!!" << std::endl;
 else
  std::cout << "Shit happened!!" << std::endl;

 return( all_passed ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- File test_cone.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
