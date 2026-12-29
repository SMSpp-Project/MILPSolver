/*--------------------------------------------------------------------------*/
/*------------------------ File test_reserved.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the columns that a :MILPSolver reserves for itself [see
 * MILPSolver::reserved_slots()] on two programs whose dynamic columns are
 * added and removed after the first solve, and on an infeasible one.
 *
 * The first one is
 *
 *     min  t + x0^2 + x1^2 + sum_k ( c_k y_k + q_k y_k^2 )
 *     s.t. x0 + x1 + sum_k y_k >= 2 ,  || ( x0 , x1 ) ||_2 <= t ,  y >= 0
 *
 * with the cone and the y_k dynamic, which MOSEK solves with the epigraph
 * tau of the quadratic part in the column it reserves [see
 * MOSEKMILPSolver::f_tau]. The y_k are added with q_k = 0 (out of the
 * support of tau) and q_k > 0 (in it, the cone growing), removed out of the
 * support and in it (its position becoming free, its row of F empty, which
 * the following y_k would otherwise inherit), added again (taking the free
 * position), and a q_k is changed; then the cone is removed and one more
 * y_k with q_k > 0 is added, which goes in tau still. The :MILPSolver of
 * LPPar-rsv-cone.txt
 * of the build solve it after each step, and a fresh copy of them, attached
 * to the Block then and detached after, solves it from scratch: the value,
 * the primal solution and the duals of the row and of the cone must be the
 * same. MOSEKMILPSolver must also have loaded the problem once only, i.e.,
 * previous_column_index() is still -1 at the end, must have one reserved
 * column, with no ColVariable, and must give 0 on it in get_col_solution().
 *
 * The second one is that of test_qcp_dual, with the quadratic rows x^2 + y^2
 * <= 2 (no linear part) and z + w^2 <= 1 (with one), and a dynamic one, w +
 * v^2 <= 100, slack. A bound, a cost, a coefficient and a side are changed
 * in place, and a continuous dynamic column y_1 is added in the first linear
 * row. Then dynamic quadratic rows come and go [see
 * MILPSolver::takes_quad_rows()]: w + v^2 <= 100 is removed; u + w^2 <= 4
 * is added (u = 4 with dual 2); x^2 + y^2 + x y <= 1 (a QuadFunction with no
 * linear part, x = y = - 1 / sqrt( 3 )) and t + v^2 <= 50 (slack) are added
 * together; z + t^2 <= 3 is added (z = 3 / 4, t = 3 / 2); a column y_3 with
 * cost - 1 / 4 is added in the row of u (y_3 = 1); y_1 is removed; z + t^2
 * <= 3 and x^2 + y^2 + x y <= 1 are removed together; and y_3, the other two
 * rows and y_1 are removed, y_1 being added again, so that the problem is
 * the one before these changes. Then a binary y_2 is added in the last
 * linear row, whose optimum then is -27, and y_1 is removed. The :MILPSolver
 * of LPPar-rsv-qcp.txt of the build are checked against a fresh copy of them
 * as above, the duals of all the rows included when the problem is
 * continuous; with y_2, the solution of the fresh copy is given as a MIP
 * start [see MILPSolver::add_mip_starts()] before the solve. CPXMILPSolver,
 * GRBMILPSolver, MOSEKMILPSolver and SCIPMILPSolver must never load the
 * problem again, and the last three must have no column other than those
 * of the Block.
 * CPXMILPSolver, which reserves the auxiliary column of each quadratic row
 * of the load [see CPXMILPSolver::cpx_quad_var_aux], must have one per
 * quadratic row, with no ColVariable, and 0 on them; u + w^2 <= 4 and t +
 * v^2 <= 50 must take for their auxiliary column the reserved ones left
 * free by w + v^2 <= 100 and by x^2 + y^2 <= 2, and z + t^2 <= 3 a fake
 * dynamic one [see MILPSolver::add_fake_cols()], which moves down with the
 * removal of y_1 and goes with its row. The second CPXMILPSolver of the
 * file solves the continuous relaxation with the feasibility pump, and
 * must have also the reserved row of the cutoff of the pump, and no column
 * of the pump [see MILPRelaxationSolver::reserved_slots()].
 *
 * The third one is the infeasible
 *
 *     min  t + x0^2 + x1^2
 *     s.t. 2 x0 + x1 >= 3 ,  x0 + 2 x1 >= 3 ,  x0 + x1 <= 7/5 ,
 *          || ( x0 , x1 ) ||_2 <= t ,  x >= 0
 *
 * where MOSEK has tau: its certificate [see get_dual_direction()] must be
 * one of the Block, i.e., - A' d + F' w equal to the multipliers of the
 * bounds on x and to 0 on t, with the value | b' d | > 0.
 *
 * With none of the :MILPSolver of the files in the build the test exits
 * with 77, which ctest reads as "skipped".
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
#include <iostream>
#include <list>
#include <map>
#include <string>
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

#include "test_common.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the tolerance of the values, and that of the solutions and the duals

static constexpr double EpsVal = 1e-6;
static constexpr double EpsSol = 1e-4;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static bool close( double a , double b , double eps )
{
 return( std::abs( a - b ) <= eps * ( 1 + std::abs( b ) ) );
 }

/*--------------------------------------------------------------------------*/
/// what a Solver gives: value, primal values and duals

struct Result {
 bool ok = false;
 double value = 0;
 std::vector< double > x;
 std::vector< double > d;
 };

/*--------------------------------------------------------------------------*/
/// the :MILPSolver of the file \p fn that the build has, with their names
/** Returns nullptr if there is none. */

static BlockSolverConfig * available( const std::string & fn ,
				      std::vector< std::string > & names )
{
 auto bsc = dynamic_cast< BlockSolverConfig * >(
				       Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 if( bsc && ( ! there ) ) {
  delete bsc;
  return( nullptr );
  }
 keep_available_Solvers( bsc , fn , there );
 names.clear();
 for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
  names.push_back( bsc->get_SolverName( i ) );
 return( bsc );
 }

/*--------------------------------------------------------------------------*/
/// solves with \p s, reading \p cols and the duals that \p duals gives

template< class Duals >
static Result solve( Solver * s , const std::vector< ColVariable * > & cols ,
		     bool dual , Duals && duals )
{
 Result r;
 auto solver = static_cast< CDASolver * >( s );
 if( solver->compute( false ) != Solver::kOK )
  return( r );
 solver->get_var_solution();
 r.ok = true;
 r.value = solver->get_var_value();
 for( auto c : cols )
  r.x.push_back( c->get_value() );
 if( dual && solver->has_dual_solution() ) {
  solver->get_dual_solution();
  duals( r.d );
  }
 return( r );
 }

/*--------------------------------------------------------------------------*/
/// compares \p a with the fresh \p b, saying what differs

static bool same( const Result & a , const Result & b )
{
 bool ok = true;
 if( ( ! a.ok ) || ( ! b.ok ) ) {
  std::cout << " not solved";
  return( false );
  }
 if( ! close( a.value , b.value , EpsVal ) ) {
  std::cout << " value " << a.value << " != " << b.value;
  ok = false;
  }
 for( std::size_t i = 0 ; i < a.x.size() ; ++i )
  if( ! close( a.x[ i ] , b.x[ i ] , EpsSol ) ) {
   std::cout << " x[" << i << "] " << a.x[ i ] << " != " << b.x[ i ];
   ok = false;
   }
 if( a.d.size() != b.d.size() ) {
  std::cout << " duals " << a.d.size() << " != " << b.d.size();
  return( false );
  }
 for( std::size_t i = 0 ; i < a.d.size() ; ++i )
  if( ! close( a.d[ i ] , b.d[ i ] , EpsSol ) ) {
   std::cout << " dual[" << i << "] " << a.d[ i ] << " != " << b.d[ i ];
   ok = false;
   }
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// whether the reserved columns of \p s are \p n, from \p first, inert

static bool check_reserved( Solver * s , int first , int n )
{
 auto ms = static_cast< MILPSolver * >( s );
 bool ok = true;
 if( ms->get_num_reserved_cols() != n ) {
  std::cout << " " << ms->get_num_reserved_cols() << " reserved columns";
  ok = false;
  }
 std::vector< double > x;
 ms->get_col_solution( x );
 for( int j = first ; j < first + n ; ++j ) {
  if( ms->variable_with_index( j ) ) {
   std::cout << " a ColVariable in reserved column " << j;
   ok = false;
   }
  if( ( std::size_t( j ) < x.size() ) && ( x[ j ] != 0 ) ) {
   std::cout << " " << x[ j ] << " in reserved column " << j;
   ok = false;
   }
  }
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// solves with every Solver of \p ab and with a fresh copy of \p fn

template< class Duals >
static bool step( AbstractBlock * ab , const std::string & fn ,
		  const std::vector< std::string > & names ,
		  const std::vector< ColVariable * > & cols , bool dual ,
		  Duals && duals , const char * what ,
		  bool start = false )
{
 std::vector< std::string > fnames;
 auto fresh = available( fn , fnames );
 const std::vector< Solver * > old( ab->get_registered_solvers().begin() ,
				    ab->get_registered_solvers().end() );

 // the attached ones first, which solve the changed problem in place
 std::vector< Result > res;
 for( auto s : old )
  res.push_back( solve( s , cols , dual , duals ) );

 // then the fresh ones, which load it from scratch
 fresh->apply( ab );
 fresh->clear();
 std::vector< Solver * > nu;
 for( auto s : ab->get_registered_solvers() )
  if( std::find( old.begin() , old.end() , s ) == old.end() )
   nu.push_back( s );
 if( nu.size() != old.size() ) {
  std::cout << what << ": " << nu.size() << " fresh Solver -> KO"
	    << std::endl;
  fresh->apply( ab );
  delete fresh;
  return( false );
  }
 bool ok = true;
 for( std::size_t i = 0 ; i < old.size() ; ++i ) {
  auto b = solve( nu[ i ] , cols , dual , duals );

  // the fresh solution as a MIP start of the attached one, which then
  // solves again
  if( start && b.ok ) {
   auto ms = static_cast< MILPSolver * >( old[ i ] );
   std::vector< int > idx;
   for( auto c : cols )
    idx.push_back( ms->index_of_variable( c ) );
   try {
    ms->add_mip_starts( { idx } , { b.x } );
    res[ i ] = solve( old[ i ] , cols , dual , duals );
    }
   catch( const std::runtime_error & ) {}  // no MIP start in the back-end
   }

  std::cout << names[ i ] << ", " << what << ":";
  const bool si = same( res[ i ] , b );
  std::cout << ( si ? " -> OK" : " -> KO" ) << std::endl;
  ok = si && ok;
  }

 fresh->apply( ab );
 delete fresh;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// the program with the cone and the quadratic Objective of the file comment

static int cone_program( void )
{
 const std::string fn = "LPPar-rsv-cone.txt";
 std::vector< std::string > names;
 auto bsc = available( fn , names );
 if( ! bsc )
  return( -1 );

 auto ab = new OwnBlock();
 auto v = new std::vector< ColVariable >( 3 );
 ab->add_static_variable( *v , "x" );
 owned( ab->get_static_variable_groups() , v );
 ColVariable * x = v->data();
 ColVariable & t = ( *v )[ 2 ];
 t.set_type( ColVariable::kNonNegative , eNoMod );

 auto y = new std::list< ColVariable >();
 ab->add_dynamic_variable( *y , "y" );
 owned( ab->get_dynamic_variable_groups() , y );

 auto r = new std::vector< FRowConstraint >( 1 );
 auto lf = new LinearFunction(
  { std::make_pair( & x[ 0 ] , 1.0 ) , std::make_pair( & x[ 1 ] , 1.0 ) } );
 ( *r )[ 0 ].set_function( lf , eNoMod );
 ( *r )[ 0 ].set_lhs( 2 , eNoMod );
 ( *r )[ 0 ].set_rhs( Inf< double >() , eNoMod );
 ab->add_static_constraint( *r , "r" );
 owned( ab->get_static_constraint_groups() , r );

 auto sv = new std::list< SOConeConstraint >( 1 );
 sv->front().set_affine_map( { & t , & x[ 0 ] , & x[ 1 ] } ,
		       { { 0 , 0 , 1 } , { 1 , 1 , 1 } , { 2 , 2 , 1 } } , 3 ,
		       {} , eNoMod );
 ab->add_dynamic_constraint( *sv , "cone" );
 owned( ab->get_dynamic_constraint_groups() , sv );

 auto f = new DQuadFunction( { { & x[ 0 ] , 0.0 , 1.0 } ,
			       { & x[ 1 ] , 0.0 , 1.0 } , { & t , 1.0 , 0.0 } } );
 auto obj = new FRealObjective( ab , f );
 obj->set_sense( Objective::eMin , eNoMod );
 ab->set_objective( obj , eNoMod );

 bsc->apply( ab );
 bsc->clear();

 // the columns compared, the y_k in the order of the list
 auto cols = [ & ]() {
  std::vector< ColVariable * > c = { & x[ 0 ] , & x[ 1 ] , & t };
  for( auto & yk : *y )
   c.push_back( & yk );
  return( c );
  };
 auto duals = [ & ]( std::vector< double > & d ) {
  d.push_back( ( *r )[ 0 ].get_dual() );
  for( auto & c : *sv )
   for( auto di : c.get_dual() )
    d.push_back( di );
  };

 // a y_k with cost c y_k + q y_k^2 , in the row with coefficient 1
 auto add = [ & ]( double c , double q ) {
  std::list< ColVariable > more( 1 );
  more.front().set_type( ColVariable::kNonNegative , eNoMod );
  ab->add_dynamic_variables( *y , more );
  lf->add_variable( & y->back() , 1.0 );
  f->add_variable( & y->back() , c , q );
  };
 auto remove = [ & ]( int k ) {
  auto it = y->begin();
  std::advance( it , k );
  ab->remove_dynamic_variable( *y , it );
  };

 bool ok = step( ab , fn , names , cols() , true , duals , "loaded" );

 add( 1.0 , 0 );
 ok = step( ab , fn , names , cols() , true , duals , "y out of tau" ) && ok;

 add( 0.5 , 1 );
 add( 0.2 , 2 );
 add( 0.8 , 0.5 );
 ok = step( ab , fn , names , cols() , true , duals , "3 y in tau" ) && ok;

 remove( 0 );
 ok = step( ab , fn , names , cols() , true , duals ,
	    "removed y out of tau" ) && ok;

 remove( 1 );
 ok = step( ab , fn , names , cols() , true , duals ,
	    "removed y in tau" ) && ok;

 add( 0.1 , 3 );
 ok = step( ab , fn , names , cols() , true , duals ,
	    "y in a free position" ) && ok;

 // the q of the first y, at position 3 in f
 f->modify_term( 3 , 0.5 , 4 );
 ok = step( ab , fn , names , cols() , true , duals , "q changed" ) && ok;

 // with no cone, the quadratic part stays in tau
 ab->remove_dynamic_constraint( *sv , sv->begin() );
 add( 0.3 , 2 );
 ok = step( ab , fn , names , cols() , true , duals ,
	    "cone removed, y in tau" ) && ok;

 // MOSEKMILPSolver has loaded the problem once, with tau reserved
 std::size_t i = 0;
 for( auto s : ab->get_registered_solvers() ) {
  if( names[ i++ ] != "MOSEKMILPSolver" )
   continue;
  std::cout << "MOSEKMILPSolver, reserved column:";
  bool mok = check_reserved( s , 3 , 1 );
  if( static_cast< MILPSolver * >( s )->previous_column_index( 0 ) != -1 ) {
   std::cout << " the problem was loaded again";
   mok = false;
   }
  std::cout << ( mok ? " -> OK" : " -> KO" ) << std::endl;
  ok = mok && ok;
  }

 bsc->apply( ab );
 delete bsc;
 delete ab;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/// whether :MILPSolver \p name adds and removes the quadratic rows in place

static bool in_place( const std::string & name )
{
 return( ( name == "CPXMILPSolver" ) || ( name == "GRBMILPSolver" ) ||
	 ( name == "MOSEKMILPSolver" ) || ( name == "SCIPMILPSolver" ) );
 }

/*--------------------------------------------------------------------------*/
/// the program with quadratic rows of the file comment

static int qcp_program( void )
{
 const std::string fn = "LPPar-rsv-qcp.txt";
 std::vector< std::string > names;
 auto bsc = available( fn , names );
 if( ! bsc )
  return( -1 );

 auto ab = new OwnBlock;
 auto vars = new std::vector< ColVariable >( 7 );
 auto & x = *vars;
 for( auto & xi : x )
  xi.set_type( ColVariable::kContinuous );
 ab->add_static_variable( x , "x" );
 owned( ab->get_static_variable_groups() , vars );

 auto bounds = new std::vector< BoxConstraint >( 7 );
 for( int i = 0 ; i < 7 ; ++i ) {
  ( *bounds )[ i ].set_variable( & x[ i ] );
  ( *bounds )[ i ].set_lhs( -10 );
  ( *bounds )[ i ].set_rhs( 10 );
  }
 ab->add_static_constraint( *bounds , "bounds" );
 owned( ab->get_static_constraint_groups() , bounds );

 auto y = new std::list< ColVariable >();
 ab->add_dynamic_variable( *y , "y" );
 owned( ab->get_dynamic_variable_groups() , y );

 auto rows = new std::vector< FRowConstraint >( 5 );
 auto & r = *rows;
 std::vector< LinearFunction * > lin;
 for( int i : { 0 , 3 , 6 } )
  lin.push_back( new LinearFunction(
			     LinearFunction::v_coeff_pair{ { & x[ i ] , 1.0 } } ) );
 r[ 0 ].set_function( lin[ 0 ] );
 r[ 1 ].set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
		     { & x[ 1 ] , 0.0 , 1.0 } , { & x[ 2 ] , 0.0 , 1.0 } } ) );
 r[ 2 ].set_function( lin[ 1 ] );
 r[ 3 ].set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
		     { & x[ 4 ] , 1.0 , 0.0 } , { & x[ 5 ] , 0.0 , 1.0 } } ) );
 r[ 4 ].set_function( lin[ 2 ] );
 const double rhs[ 5 ] = { 4 , 2 , 5 , 1 , 3 };
 for( int i = 0 ; i < 5 ; ++i ) {
  r[ i ].set_lhs( - Inf< double >() );
  r[ i ].set_rhs( rhs[ i ] );
  }
 ab->add_static_constraint( r , "rows" );
 owned( ab->get_static_constraint_groups() , rows );

 // the dynamic quadratic rows: q x + sum_j q_j x_j^2 <= rhs
 auto dr = new std::list< FRowConstraint >();
 auto qrow = []( std::list< FRowConstraint > & l ,
		 DQuadFunction::v_coeff_triple && t , double rhs ) {
  l.emplace_back();
  l.back().set_function( new DQuadFunction( std::move( t ) ) );
  l.back().set_lhs( - Inf< double >() );
  l.back().set_rhs( rhs );
  return( & l.back() );
  };
 auto d0 = qrow( *dr ,
		 { { & x[ 5 ] , 1.0 , 0.0 } , { & x[ 0 ] , 0.0 , 1.0 } } , 100 );
 ab->add_dynamic_constraint( *dr , "qrows" );
 owned( ab->get_dynamic_constraint_groups() , dr );

 auto of = new LinearFunction(
  LinearFunction::v_coeff_pair{ { & x[ 0 ] , -1.0 } , { & x[ 1 ] , 1.0 } ,
                                { & x[ 2 ] , 1.0 } , { & x[ 3 ] , -2.0 } ,
                                { & x[ 4 ] , -1.0 } , { & x[ 6 ] , -3.0 } } );
 auto obj = new FRealObjective( ab , of );
 obj->set_sense( Objective::eMin );
 ab->set_objective( obj );

 bsc->apply( ab );
 bsc->clear();

 auto cols = [ & ]() {
  std::vector< ColVariable * > c;
  for( auto & xi : x )
   c.push_back( & xi );
  for( auto & yk : *y )
   c.push_back( & yk );
  return( c );
  };
 auto duals = [ & ]( std::vector< double > & d ) {
  for( auto & ri : r )
   d.push_back( ri.get_dual() );
  for( auto & ri : *dr )
   d.push_back( ri.get_dual() );
  };

 // the rows of dr of the given addresses removed together
 auto remove = [ & ]( const std::vector< FRowConstraint * > & which ) {
  std::vector< std::list< FRowConstraint >::iterator > its;
  for( auto it = dr->begin() ; it != dr->end() ; ++it )
   if( std::find( which.begin() , which.end() , & *it ) != which.end() )
    its.push_back( it );
  ab->remove_dynamic_constraints( *dr , its );
  };

 // a check of the :MILPSolver that add and remove the quadratic rows in
 // place, which must also not have loaded the problem again; cpx() checks
 // CPXMILPSolver only
 auto inplace = [ & ]( const char * what , auto && check ,
		       bool only_cpx = false ) {
  std::size_t k = 0;
  bool all = true;
  for( auto s : ab->get_registered_solvers() ) {
   const auto & name = names[ k++ ];
   if( ( name != "CPXMILPSolver" ) &&
       ( only_cpx || ( ! in_place( name ) ) ) )
    continue;
   auto ms = static_cast< MILPSolver * >( s );
   std::cout << name << ", " << what << ":";
   bool cok = check( ms );
   if( ms->previous_column_index( 0 ) != -1 ) {
    std::cout << " the problem was loaded again";
    cok = false;
    }
   std::cout << ( cok ? " -> OK" : " -> KO" ) << std::endl;
   all = cok && all;
   }
  return( all );
  };
 auto cpx = [ & ]( const char * what , auto && check ) {
  return( inplace( what , check , true ) );
  };

 // a y >= 0, or binary, in the row of lin[ k ], with cost c
 auto add = [ & ]( int k , double c , bool binary ) {
  std::list< ColVariable > more( 1 );
  more.front().set_type( binary ? ColVariable::kBinary
                                : ColVariable::kNonNegative , eNoMod );
  ab->add_dynamic_variables( *y , more );
  lin[ k ]->add_variable( & y->back() , 1.0 );
  of->add_variable( & y->back() , c );
  };

 bool ok = step( ab , fn , names , cols() , true , duals , "loaded" );

 // changes made in place: a bound, a cost, a coefficient, a side
 ( *bounds )[ 3 ].set_rhs( 4 );
 of->modify_coefficient( 0 , -1.5 );
 lin[ 2 ]->modify_coefficient( 0 , 2.0 );
 r[ 2 ].set_rhs( 6 );
 ok = step( ab , fn , names , cols() , true , duals , "in place" ) && ok;

 // one reserved column per quadratic row of the load
 ok = cpx( "in place" , [ & ]( MILPSolver * ms ) {
   return( check_reserved( ms , 7 , 3 ) ); } ) && ok;

 // the reserved row of the cutoff of the feasibility pump, and no column
 // of the pump, the program having no integer variable at the load, in
 // CPXMILPSolver with the pump only [see
 // MILPRelaxationSolver::reserved_slots()]
 ok = cpx( "columns and rows of the pump" , [ & ]( MILPSolver * ms ) {
   auto rs = dynamic_cast< MILPRelaxationSolver * >( ms );
   const auto i = ms->int_par_str2idx( "intRoundRelaxation" );
   const int nr = ( ms->get_int_par( i ) == 2 ) ? 1 : 0;
   if( rs && ( rs->get_num_pump_cols() == 0 ) &&
       ( rs->get_num_pump_rows() == nr ) &&
       ( ms->get_num_reserved_rows() == nr ) )
    return( true );
   if( rs )
    std::cout << " " << rs->get_num_pump_cols() << " columns, "
	      << rs->get_num_pump_rows() << " rows of the pump";
   return( false ); } ) && ok;

 // back to the problem of the file comment
 ( *bounds )[ 3 ].set_rhs( 10 );
 of->modify_coefficient( 0 , -1.0 );
 lin[ 2 ]->modify_coefficient( 0 , 1.0 );
 r[ 2 ].set_rhs( 5 );

 add( 0 , -0.5 , false );
 ok = step( ab , fn , names , cols() , true , duals , "y_1 added" ) && ok;

 // the dynamic quadratic rows, changed in place: the number of the
 // columns, and of the fake ones among them, which only CPXMILPSolver has
 // [see CPXMILPSolver::cpx_take_aux()]
 std::map< MILPSolver * , int > ncols;
 auto counts = [ & ]( int n , int nfake ) {
  return( [ & , n , nfake ]( MILPSolver * ms ) {
    const bool c = ( ms->classname() == "CPXMILPSolver" );
    const int nc = ncols[ ms ] + ( c ? n : n - nfake );
    bool cok = true;
    if( ms->get_numcols() != nc ) {
     std::cout << " " << ms->get_numcols() << " columns, not " << nc;
     cok = false;
     }
    if( ms->get_num_fake_cols() != ( c ? nfake : 0 ) ) {
     std::cout << " " << ms->get_num_fake_cols() << " fake columns";
     cok = false;
     }
    return( cok );
    } );
  };
 inplace( "y_1 added" , [ & ]( MILPSolver * ms ) {
   ncols[ ms ] = ms->get_numcols();
   return( true ); } );

 remove( { d0 } );
 ok = step( ab , fn , names , cols() , true , duals ,
	    "row of the load removed" ) && ok;
 ok = inplace( "row of the load removed" , counts( 0 , 0 ) ) && ok;

 // its reserved column is taken by the new row
 FRowConstraint * d1;
 {
  std::list< FRowConstraint > more;
  d1 = qrow( more , { { & x[ 3 ] , 1.0 , 0.0 } , { & x[ 5 ] , 0.0 , 1.0 } } ,
	     4 );
  ab->add_dynamic_constraints( *dr , more );
  }
 ok = step( ab , fn , names , cols() , true , duals ,
	    "quadratic row added" ) && ok;
 ok = inplace( "quadratic row added" , counts( 0 , 0 ) ) && ok;

 // one with no linear part and one with, which takes the reserved column of
 // x^2 + y^2 <= 2
 FRowConstraint * d2 , * d3;
 {
  std::list< FRowConstraint > more;
  more.emplace_back();
  d2 = & more.back();
  d2->set_function( new QuadFunction(
	     { { & x[ 1 ] , 0.0 , 1.0 } , { & x[ 2 ] , 0.0 , 1.0 } } ,
	     { { 1 , 0 , 1.0 } } ) );
  d2->set_lhs( - Inf< double >() );
  d2->set_rhs( 1 );
  d3 = qrow( more , { { & x[ 6 ] , 1.0 , 0.0 } , { & x[ 0 ] , 0.0 , 1.0 } } ,
	     50 );
  ab->add_dynamic_constraints( *dr , more );
  }
 ok = step( ab , fn , names , cols() , true , duals ,
	    "two quadratic rows added" ) && ok;
 ok = inplace( "two quadratic rows added" , counts( 0 , 0 ) ) && ok;

 // no reserved column is left: this one has a fake dynamic one
 FRowConstraint * d4;
 {
  std::list< FRowConstraint > more;
  d4 = qrow( more , { { & x[ 4 ] , 1.0 , 0.0 } , { & x[ 6 ] , 0.0 , 1.0 } } ,
	     3 );
  ab->add_dynamic_constraints( *dr , more );
  }
 ok = step( ab , fn , names , cols() , true , duals ,
	    "row with a fake column added" ) && ok;
 ok = inplace( "row with a fake column added" , counts( 1 , 1 ) ) && ok;

 // a column after the fake one, then one before it removed
 add( 1 , -0.25 , false );
 ok = step( ab , fn , names , cols() , true , duals , "y_3 added" ) && ok;
 ok = inplace( "y_3 added" , counts( 2 , 1 ) ) && ok;

 ab->remove_dynamic_variable( *y , y->begin() );
 ok = step( ab , fn , names , cols() , true , duals , "y_1 removed" ) && ok;
 ok = inplace( "y_1 removed" , counts( 1 , 1 ) ) && ok;

 remove( { d4 , d2 } );
 ok = step( ab , fn , names , cols() , true , duals ,
	    "two quadratic rows removed" ) && ok;
 ok = inplace( "two quadratic rows removed" , counts( 0 , 0 ) ) && ok;

 // back to the problem before the quadratic rows
 ab->remove_dynamic_variable( *y , y->begin() );
 remove( { d1 , d3 } );
 add( 0 , -0.5 , false );
 ok = step( ab , fn , names , cols() , true , duals , "y_1 back" ) && ok;
 ok = inplace( "y_1 back" , [ & ]( MILPSolver * ms ) {
   return( counts( 0 , 0 )( ms ) &&
	   ( ( ms->classname() != "CPXMILPSolver" ) ||
	     check_reserved( ms , 7 , 3 ) ) ); } ) && ok;

 // the optimum without y_2, whose x is feasible with y_2 = 0
 std::vector< double > x0;
 for( auto & xi : x )
  x0.push_back( xi.get_value() );

 add( 2 , -4 , true );
 ok = step( ab , fn , names , cols() , false , duals , "y_2 added" ,
	    true ) && ok;

 // the value with y_2 = 1
 std::size_t i = 0;
 for( auto s : ab->get_registered_solvers() ) {
  auto solver = static_cast< CDASolver * >( s );
  std::cout << names[ i++ ] << ", optimum with y_2:";
  bool sok = ( solver->compute( false ) == Solver::kOK ) &&
	     close( solver->get_var_value() , -27 , EpsVal );
  if( ! sok )
   std::cout << " " << solver->get_var_value() << " != -27";
  std::cout << ( sok ? " -> OK" : " -> KO" ) << std::endl;
  ok = sok && ok;
  }

 ab->remove_dynamic_variable( *y , y->begin() );
 ok = step( ab , fn , names , cols() , false , duals , "y_1 removed" ) && ok;

 // CPXMILPSolver has the column v of z + w^2 <= 1, and inert ones for
 // x^2 + y^2 <= 2 and w + v^2 <= 100, after the 7 static ones
 ok = cpx( "reserved columns" , [ & ]( MILPSolver * ms ) {
   return( check_reserved( ms , 7 , 3 ) ); } ) && ok;

 // a MIP start after a solve, worse than the optimum: the x of the optimum
 // without y_2, with x_3 lowered by 1, and y_2 = 0, which is then fixed,
 // so that the solution of the previous solve, which SCIP keeps as a
 // candidate, is infeasible. With MILPCfg-start-SCIP.txt, i.e., intMaxSol
 // 1 and no duals, which keep SCIP from storing solutions, the MIP start is
 // the solution of SCIPMILPSolver
 auto start = dynamic_cast< ComputeConfig * >(
		     Configuration::deserialize( "MILPCfg-start-SCIP.txt" ) );
 x0[ 3 ] -= 1;
 x0.push_back( 0 );
 y->back().set_value( 0 );
 y->back().is_fixed( true );
 i = 0;
 for( auto s : ab->get_registered_solvers() ) {
  if( ( names[ i++ ] != "SCIPMILPSolver" ) || ( ! start ) )
   continue;
  auto ms = static_cast< MILPSolver * >( s );
  ms->set_ComputeConfig( start );
  std::vector< int > idx;
  for( auto c : cols() )
   idx.push_back( ms->index_of_variable( c ) );
  ms->add_mip_starts( { idx } , { x0 } );
  ms->compute( false );
  ms->get_var_solution( nullptr );
  std::cout << "SCIPMILPSolver, MIP start after a solve:";
  bool sok = true;
  const auto c = cols();
  for( std::size_t j = 0 ; j < c.size() ; ++j )
   if( ! close( c[ j ]->get_value() , x0[ j ] , EpsSol ) ) {
    std::cout << " x[" << j << "] " << c[ j ]->get_value() << " != "
	      << x0[ j ];
    sok = false;
    }
  std::cout << ( sok ? " -> OK" : " -> KO" ) << std::endl;
  ok = sok && ok;
  }
 if( ! start ) {
  std::cout << "MILPCfg-start-SCIP.txt is not a ComputeConfig -> KO"
	    << std::endl;
  ok = false;
  }
 delete start;

 bsc->apply( ab );
 delete bsc;
 delete ab;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/// the infeasible program with the cone of the file comment

static int farkas_program( void )
{
 const std::string fn = "LPPar-rsv-cone.txt";
 std::vector< std::string > names;
 auto bsc = available( fn , names );
 if( ! bsc )
  return( -1 );

 auto ab = new OwnBlock();
 auto v = new std::vector< ColVariable >( 3 );
 ab->add_static_variable( *v , "x" );
 owned( ab->get_static_variable_groups() , v );
 ColVariable * x = v->data();
 ColVariable & t = ( *v )[ 2 ];

 auto bx = new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  ( *bx )[ i ].set_variable( & x[ i ] );
  ( *bx )[ i ].set_lhs( 0 );
  ( *bx )[ i ].set_rhs( Inf< double >() );
  }
 ab->add_static_constraint( *bx , "bounds" );
 owned( ab->get_static_constraint_groups() , bx );

 // 2 x0 + x1 >= 3 , x0 + 2 x1 >= 3 , x0 + x1 <= 7 / 5
 const double a[ 3 ][ 2 ] = { { 2 , 1 } , { 1 , 2 } , { 1 , 1 } };
 const double lhs[ 3 ] = { 3 , 3 , - Inf< double >() };
 const double rhs[ 3 ] = { Inf< double >() , Inf< double >() , 1.4 };
 auto r = new std::vector< FRowConstraint >( 3 );
 for( int i = 0 ; i < 3 ; ++i ) {
  ( *r )[ i ].set_function( new LinearFunction(
   { std::make_pair( & x[ 0 ] , a[ i ][ 0 ] ) ,
     std::make_pair( & x[ 1 ] , a[ i ][ 1 ] ) } ) , eNoMod );
  ( *r )[ i ].set_lhs( lhs[ i ] , eNoMod );
  ( *r )[ i ].set_rhs( rhs[ i ] , eNoMod );
  }
 ab->add_static_constraint( *r , "r" );
 owned( ab->get_static_constraint_groups() , r );

 auto sv = new std::vector< SOConeConstraint >( 1 );
 sv->front().set_affine_map( { & t , & x[ 0 ] , & x[ 1 ] } ,
		       { { 0 , 0 , 1 } , { 1 , 1 , 1 } , { 2 , 2 , 1 } } , 3 ,
		       {} , eNoMod );
 ab->add_static_constraint( *sv , "cone" );
 owned( ab->get_static_constraint_groups() , sv );

 auto f = new DQuadFunction( { { & x[ 0 ] , 0.0 , 1.0 } ,
			       { & x[ 1 ] , 0.0 , 1.0 } , { & t , 1.0 , 0.0 } } );
 auto obj = new FRealObjective( ab , f );
 obj->set_sense( Objective::eMin , eNoMod );
 ab->set_objective( obj , eNoMod );

 bsc->apply( ab );
 bsc->clear();

 bool ok = true;
 std::size_t k = 0;
 for( auto s : ab->get_registered_solvers() ) {
  auto ms = static_cast< MILPSolver * >( s );
  std::cout << names[ k++ ] << ", infeasible:";
  const int status = ms->compute( false );
  if( ms->get_num_reserved_cols() != 1 ) {
   std::cout << " " << ms->get_num_reserved_cols() << " reserved columns";
   ok = false;
   }
  if( ( status != Solver::kInfeasible ) || ( ! ms->has_dual_direction() ) ) {
   std::cout << " status " << status << ", no certificate -> KO"
	     << std::endl;
   ok = false;
   continue;
   }
  ms->get_dual_direction();
  const double val = ms->get_dual_direction_value();

  // the certificate: d on the rows, z on the bounds, w on the cone, with
  // - A' d + F' w equal to z on x0 and x1 and to 0 on t, and its value
  // positive and | b' d |, the cone and the bounds having no constant,
  // the multipliers of the cone of tau being left out [see
  // MOSEKMILPSolver::get_dual_direction()]
  double d[ 3 ];
  for( int i = 0 ; i < 3 ; ++i )
   d[ i ] = ( *r )[ i ].get_dual();
  const auto & w = sv->front().get_dual();
  double bd = 0;
  for( int i = 0 ; i < 3 ; ++i )
   bd += d[ i ] * ( std::isfinite( lhs[ i ] ) ? lhs[ i ] : rhs[ i ] );
  double scale = std::abs( val ) + std::abs( bd );
  for( int i = 0 ; i < 3 ; ++i )
   scale += std::abs( d[ i ] );
  std::cout << " value " << val << " , b' d " << bd << " , d (" << d[ 0 ]
	    << " , " << d[ 1 ] << " , " << d[ 2 ] << ") , w (";
  for( auto wi : w )
   std::cout << " " << wi;
  std::cout << " ) , z (" << ( *bx )[ 0 ].get_dual() << " , "
	    << ( *bx )[ 1 ].get_dual() << ")";

  bool fok = ( val > 0 ) &&
	     ( std::abs( val - std::abs( bd ) ) <= 1e-6 * scale );
  if( w.size() == 3 ) {
   for( int j = 0 ; j < 2 ; ++j ) {
    const double res = - ( a[ 0 ][ j ] * d[ 0 ] + a[ 1 ][ j ] * d[ 1 ] +
			   a[ 2 ][ j ] * d[ 2 ] ) + w[ j + 1 ] -
                       ( *bx )[ j ].get_dual();
    if( std::abs( res ) > 1e-6 * scale ) {
     std::cout << " , residual " << res << " on x" << j;
     fok = false;
     }
    }
   if( std::abs( w[ 0 ] ) > 1e-6 * scale ) {
    std::cout << " , residual " << w[ 0 ] << " on t";
    fok = false;
    }
   }
  else
   fok = false;
  std::cout << ( fok ? " -> OK" : " -> KO" ) << std::endl;
  ok = fok && ok;
  }

 bsc->apply( ab );
 delete bsc;
 delete ab;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const int c = cone_program();
 const int q = qcp_program();
 const int g = farkas_program();

 if( ( c < 0 ) && ( q < 0 ) && ( g < 0 ) ) {
  std::cout << "no :MILPSolver in this build" << std::endl;
  return( 77 );
  }

 return( ( c > 0 ) || ( q > 0 ) || ( g > 0 ) ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File test_reserved.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
