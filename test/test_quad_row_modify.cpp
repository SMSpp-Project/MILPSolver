/*--------------------------------------------------------------------------*/
/*--------------------- File test_quad_row_modify.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a change of a row with a DQuadFunction reaches a :MILPSolver
 * right: the problem
 *
 *     min  - x_1 - 2 x_2
 *     s.t. q_1 x_1^2 + q_2 x_2^2 + l_1 x_1 <= r
 *          -10 <= x_i <= 10
 *
 * is loaded and solved, then (i) the coefficients q_1 and l_1 are changed by
 * DQuadFunction::modify_term(), (ii) the right-hand side r is changed, and
 * (iii) a Variable is removed from the DQuadFunction, and after each change
 * the problem is solved again and the value is compared with that of a fresh
 * Solver of the same type loaded with the changed data.
 *
 * Then the row x_1^2 + x_2^2 + x_1 <= 4 is dynamic, out of the problem at
 * the load, which is then an LP of value -30: it is added, x_1 is made
 * integer and then continuous again, the row is removed and added again,
 * and after each change the value is compared with that of a fresh Solver
 * of the same problem. CPXMILPSolver, GRBMILPSolver, MOSEKMILPSolver and
 * SCIPMILPSolver, which add and remove the row in place [see
 * MILPSolver::takes_quad_rows()], must not have loaded the problem
 * again; CPXMILPSolver has the auxiliary column of the row among the fake
 * dynamic ones [see MILPSolver::add_fake_cols()], the others none, and
 * CPXMILPSolver and GRBMILPSolver must have a basis [see get_State()] when
 * the problem is an LP, at the load and once the row is removed, i.e., must
 * have given their solver back an LP.
 *
 * Last, the problem
 *
 *     min  x_2
 *     s.t. 1 <= x_1^2 + x_2^2 <= 4 ,  0 <= x_1 <= 1 / 2 ,  0 <= x_2 <= 10
 *
 * whose left-hand side binds, at x_2 = sqrt( 3 ) / 2, is solved, and then
 * the one with 1 <= x_1^2 + x_2^2 + x_2 <= 6, at x_2 = 1 / 2: the ranged
 * row is nonconvex, so a back-end may refuse it, throwing or failing, but
 * it must not solve another problem, not even at the next compute(), and
 * GRBMILPSolver and SCIPMILPSolver must solve both. The same is done with
 * the ranged row dynamic, added to the problem with no row, whose value is
 * 0, and then removed, which a :MILPSolver that adds and removes the
 * quadratic rows in place must do without loading the problem again.
 *
 * Last, MOSEKMILPSolver, on min t with t >= || ( x_1 , x_2 ) || (a
 * SOConeConstraint) and x_1 = 3, x_2 = 4, must refuse the dynamic
 * quadratic row x_1^2 <= 10 when it is added, throwing
 * std::invalid_argument, as it refuses a problem with quadratic rows and
 * ConeConstraint at the load, then refuse the problem until the row is
 * removed, and then solve it again, of value 5: the Modification of the
 * removal must not reach the problem loaded again without the row.
 *
 * Each other :MILPSolver of the build, which does not take quadratic rows
 * [see MILPSolver::takes_quad_rows()], must refuse the problem of the file
 * comment, by an exception, and refuse it again, with the same one, at the
 * next compute(). Then it solves min - x_1 - x_2 with x in [ 0 , 10 ], of
 * value - 20; the dynamic row x_1^2 + x_2^2 <= 4 is added, and compute()
 * must throw std::invalid_argument with the message of the load, and refuse
 * the problem at the next compute(), until the row is removed, after which
 * the value is - 20 again; one that does not solve the LP is skipped.
 *
 * Last, min y with y >= 0 in a sub-Block, with x = 2 of the father, which
 * is not a column [see Solver::compute()], has the row y + x^2 >= 5 at the
 * load, or gets it added after a solve, or gets the cone y >= || x ||
 * added: as x has no place in a quadratic row or in a cone, compute() must
 * refuse the problem, and refuse it again at the next one, until the row or
 * the cone is removed, after which the value is 0. CPXMILPSolver,
 * GRBMILPSolver, MOSEKMILPSolver, SCIPMILPSolver, HiGHSMILPSolver,
 * DAQPMILPSolver and ClarabelMILPSolver are checked, one that does not
 * solve the LP being skipped.
 *
 * Each :MILPSolver among CPXMILPSolver, GRBMILPSolver, MOSEKMILPSolver and
 * SCIPMILPSolver, the ones that take quadratic rows, that is not in the
 * factory is skipped.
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
#include <list>

#include "AbstractBlock.h"

#include "ConeConstraint.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "OneVarConstraint.h"

#include "Solver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

struct Data {
 double q1 , q2 , l1 , r;
 bool both;          // whether x_2 is in the row
 bool row = true;    // whether the row is there
 bool int0 = false;  // whether x_1 is integer
 };

struct Problem {
 AbstractBlock * block;
 std::vector< ColVariable > * x;
 FRowConstraint * row;
 DQuadFunction * f;
 };

/// the function of the row of \p d
static DQuadFunction * row_function( const Data & d ,
				     std::vector< ColVariable > & x )
{
 DQuadFunction::v_coeff_triple terms = { { & x[ 0 ] , d.l1 , d.q1 } };
 if( d.both )
  terms.emplace_back( & x[ 1 ] , 0.0 , d.q2 );
 return( new DQuadFunction( std::move( terms ) ) );
 }

/*--------------------------------------------------------------------------*/

static Problem make_problem( const Data & d )
{
 auto block = new OwnBlock;

 auto x = new std::vector< ColVariable >( 2 );
 block->add_static_variable( * x , "x" );
 owned( block->get_static_variable_groups() , x );

 auto & box = * new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  box[ i ].set_variable( & ( * x )[ i ] );
  box[ i ].set_lhs( -10 );
  box[ i ].set_rhs( 10 );
  }
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );

 if( d.int0 )
  ( * x )[ 0 ].set_type( ColVariable::kInteger , eNoMod );

 FRowConstraint * row = nullptr;
 DQuadFunction * f = nullptr;
 if( d.row ) {
  row = new FRowConstraint;
  f = row_function( d , * x );
  row->set_function( f );
  row->set_lhs( - Inf< double >() );
  row->set_rhs( d.r );
  block->add_static_constraint( * row , "row" );
  owned( block->get_static_constraint_groups() , row );
  }

 auto obj = new FRealObjective( block , new LinearFunction(
		     { { & ( * x )[ 0 ] , -1.0 } , { & ( * x )[ 1 ] , -2.0 } } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 return( Problem{ block , x , row , f } );
 }

/*--------------------------------------------------------------------------*/

static bool solve( Solver * s , double & value )
{
 int status;
 try {
  status = s->compute();
  }
 catch( std::exception & e ) {
  std::cout << "  " << e.what() << std::endl;
  return( false );
  }
 if( ( status < Solver::kOK ) || ( status >= Solver::kError ) )
  return( false );
 value = s->get_var_value();
 return( true );
 }

/*--------------------------------------------------------------------------*/

static bool fresh_value( const std::string & name , const Data & d ,
			 double & value )
{
 auto q = make_problem( d );
 auto s = Solver::new_Solver( name );
 s->set_par( Solver::intLogVerb , 0 );
 q.block->register_Solver( s );
 const bool ok = solve( s , value );
 q.block->unregister_Solver( s );
 delete s;
 delete q.block;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// whether :MILPSolver \p name adds and removes the quadratic rows in place

static bool in_place( const std::string & name )
{
 return( ( name == "CPXMILPSolver" ) || ( name == "GRBMILPSolver" ) ||
	 ( name == "MOSEKMILPSolver" ) || ( name == "SCIPMILPSolver" ) );
 }

/*--------------------------------------------------------------------------*/
/// the row of the file comment added, removed and added again, dynamic

static int dynamic_row( const std::string & name )
{
 Data d{ 1 , 1 , 1 , 4 , true , false };
 auto block = new OwnBlock;
 auto x = new std::vector< ColVariable >( 2 );
 block->add_static_variable( * x , "x" );
 owned( block->get_static_variable_groups() , x );
 auto & box = * new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  box[ i ].set_variable( & ( * x )[ i ] );
  box[ i ].set_lhs( -10 );
  box[ i ].set_rhs( 10 );
  }
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );
 auto rows = new std::list< FRowConstraint >();
 block->add_dynamic_constraint( * rows , "row" );
 owned( block->get_dynamic_constraint_groups() , rows );
 auto obj = new FRealObjective( block , new LinearFunction(
		     { { & ( * x )[ 0 ] , -1.0 } , { & ( * x )[ 1 ] , -2.0 } } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 auto s = Solver::new_Solver( name );
 s->set_par( Solver::intLogVerb , 0 );
 block->register_Solver( s );
 auto ms = dynamic_cast< MILPSolver * >( s );

 int failures = 0;
 auto check = [ & ]( const std::string & what , int quad ,
		    bool basis = false ) {
  double value , fresh = 0;
  bool ok = solve( s , value ) && fresh_value( name , d , fresh ) &&
	    ( std::abs( value - fresh ) <=
	      1e-6 * std::max( 1.0 , std::abs( fresh ) ) );
  std::cout << name << ", dynamic row " << what << ": " << value
	    << " against " << fresh;
  if( ms && in_place( name ) ) {
   if( basis && ( ( name == "CPXMILPSolver" ) ||
		  ( name == "GRBMILPSolver" ) ) ) {
    // an LP again, solved by the simplex
    auto st = ms->get_State();
    auto mst = dynamic_cast< MILPSolverState * >( st );
    if( ( ! mst ) || mst->col_stat.empty() ) {
     std::cout << ", no basis";
     ok = false;
     }
    delete st;
    }
   if( ms->previous_column_index( 0 ) != -1 ) {
    std::cout << ", loaded again";
    ok = false;
    }
   if( ms->get_numquadrows() != quad ) {
    std::cout << ", " << ms->get_numquadrows() << " quadratic rows";
    ok = false;
    }
   if( ms->get_num_fake_cols() !=
       ( ( name == "CPXMILPSolver" ) ? quad : 0 ) ) {
    std::cout << ", " << ms->get_num_fake_cols() << " fake columns";
    ok = false;
    }
   }
  std::cout << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;
  };

 auto add = [ & ]( void ) {
  std::list< FRowConstraint > more( 1 );
  more.front().set_function( row_function( d , * x ) );
  more.front().set_lhs( - Inf< double >() );
  more.front().set_rhs( d.r );
  block->add_dynamic_constraints( * rows , more );
  };

 d.row = false;
 check( "out" , 0 , true );
 add();
 d.row = true;
 check( "added" , 1 );

 // the integrality of x_1 changed while the row is there
 ( * x )[ 0 ].set_type( ColVariable::kInteger );
 d.int0 = true;
 check( "added, x_1 integer" , 1 );
 ( * x )[ 0 ].set_type( ColVariable::kContinuous );
 d.int0 = false;
 check( "added, x_1 continuous again" , 1 );

 block->remove_dynamic_constraint( * rows , rows->begin() );
 d.row = false;
 check( "removed" , 0 , true );
 add();
 d.row = true;
 check( "added again" , 1 );

 block->unregister_Solver( s );
 delete s;
 delete block;
 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// the ranged rows of the file comment, with ( \p lin ) or without a linear
/// part, at the load or, if \p dyn, dynamic, added to the problem with no
/// row and then removed

static int ranged_row( const std::string & name , bool lin , bool dyn )
{
 auto block = new OwnBlock;
 auto x = new std::vector< ColVariable >( 2 );
 block->add_static_variable( * x , "x" );
 owned( block->get_static_variable_groups() , x );
 auto & box = * new std::vector< BoxConstraint >( 2 );
 const double ub[ 2 ] = { 0.5 , 10 };
 for( int i = 0 ; i < 2 ; ++i ) {
  box[ i ].set_variable( & ( * x )[ i ] );
  box[ i ].set_lhs( 0 );
  box[ i ].set_rhs( ub[ i ] );
  }
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );
 // the row, given to the Block at once if static, else kept in rows
 std::list< FRowConstraint > rows( 1 );
 auto & row = dyn ? rows.front() : * new FRowConstraint;
 row.set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
	     { & ( * x )[ 0 ] , 0.0 , 1.0 } ,
	     { & ( * x )[ 1 ] , lin ? 1.0 : 0.0 , 1.0 } } ) );
 row.set_lhs( 1 );
 row.set_rhs( lin ? 6 : 4 );
 auto dr = dyn ? new std::list< FRowConstraint >() : nullptr;
 if( dyn ) {
  block->add_dynamic_constraint( * dr , "row" );
  owned( block->get_dynamic_constraint_groups() , dr );
  }
 else {
  block->add_static_constraint( row , "row" );
  owned( block->get_static_constraint_groups() , & row );
  }
 auto obj = new FRealObjective( block , new LinearFunction(
			     { { & ( * x )[ 1 ] , 1.0 } } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 const double star = lin ? 0.5 : std::sqrt( 0.75 );
 const bool must = ( name == "GRBMILPSolver" ) || ( name == "SCIPMILPSolver" );
 const std::string what = std::string( "ranged row " ) +
                          ( lin ? "with" : "without" ) + " a linear part" +
                          ( dyn ? ", dynamic" : "" );
 int failures = 0;

 // the value, star if the row is \p in and 0 if not, or a refusal if
 // the back-end needs not solve it
 auto check = [ & ]( Solver * s , const std::string & step , bool in ) {
  double value;
  bool solved = false;
  try {
   solved = solve( s , value );
   }
  catch( std::exception & e ) {
   std::cout << "  " << e.what() << std::endl;
   }
  const double v = in ? star : 0;
  bool ok = solved ? ( std::abs( value - v ) <= 1e-5 ) : ( ! must );
  std::cout << name << ", " << what << step << ": ";
  if( solved )
   std::cout << value << " against " << v;
  else
   std::cout << "refused";
  auto ms = dynamic_cast< MILPSolver * >( s );
  if( dyn && solved && ms && in_place( name ) &&
      ( ms->previous_column_index( 0 ) != -1 ) ) {
   std::cout << ", loaded again";
   ok = false;
   }
  std::cout << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;
  return( solved );
  };

 // a back-end that loads the problem when attached may refuse it there
 auto s = Solver::new_Solver( name );
 s->set_par( Solver::intLogVerb , 0 );
 try {
  block->register_Solver( s );
  // a refused problem is refused again, rather than solved without the
  // row, by the next compute()
  bool solved = check( s , "" , ! dyn );
  if( ( ! solved ) && ( ! dyn ) )
   check( s , ", again" , true );
  if( solved && dyn ) {
   block->add_dynamic_constraints( * dr , rows );
   if( check( s , " added" , true ) ) {
    block->remove_dynamic_constraint( * dr , dr->begin() );
    check( s , " removed" , false );
    }
   else
    check( s , " added, again" , true );
   }
  }
 catch( std::exception & e ) {
  std::cout << name << ", " << what << ": refused (" << e.what() << ")"
	    << ( must ? " -> KO" : " -> OK" ) << std::endl;
  if( must )
   ++failures;
  if( ! dyn )
   check( s , ", again" , true );
  }

 try {
  block->unregister_Solver( s );
  }
 catch( std::exception & ) {}
 delete s;
 delete block;
 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// a dynamic quadratic row added to a problem with a ConeConstraint, which
/// MOSEKMILPSolver refuses as at the load

static int cone_refusal( void )
{
 const std::string name = "MOSEKMILPSolver";
 if( ! Solver::has_Solver( name ) )
  return( 0 );

 // min t with t >= || ( x_1 , x_2 ) ||, x_1 = 3, x_2 = 4: t = 5
 auto block = new OwnBlock;
 auto x = new std::vector< ColVariable >( 3 );
 block->add_static_variable( * x , "x" );
 owned( block->get_static_variable_groups() , x );
 auto & box = * new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  box[ i ].set_variable( & ( * x )[ i + 1 ] );
  box[ i ].set_lhs( 3 + i );
  box[ i ].set_rhs( 3 + i );
  }
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );
 auto sv = new std::vector< SOConeConstraint >( 1 );
 sv->front().set_affine_map( { & ( * x )[ 0 ] , & ( * x )[ 1 ] ,
			       & ( * x )[ 2 ] } ,
			     { { 0 , 0 , 1 } , { 1 , 1 , 1 } , { 2 , 2 , 1 } } ,
			     3 , {} , eNoMod );
 block->add_static_constraint( * sv , "cone" );
 owned( block->get_static_constraint_groups() , sv );
 auto dr = new std::list< FRowConstraint >();
 block->add_dynamic_constraint( * dr , "row" );
 owned( block->get_dynamic_constraint_groups() , dr );
 auto obj = new FRealObjective( block , new LinearFunction(
			     { { & ( * x )[ 0 ] , 1.0 } } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 auto s = Solver::new_Solver( name );
 s->set_par( Solver::intLogVerb , 0 );
 block->register_Solver( s );
 double value = 0;
 int failures = 0;
 auto check = [ & ]( const std::string & step , bool ok ) {
  std::cout << name << ", " << step << ( ok ? " -> OK" : " -> KO" )
	    << std::endl;
  if( ! ok )
   ++failures;
  };
 check( "cone: " + std::to_string( value ) ,
	solve( s , value ) && ( std::abs( value - 5 ) <= 1e-6 ) );

 // x_1^2 <= 10 is added: the Modification is refused
 std::list< FRowConstraint > more( 1 );
 more.front().set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
			     { & ( * x )[ 1 ] , 0.0 , 1.0 } } ) );
 more.front().set_lhs( - Inf< double >() );
 more.front().set_rhs( 10 );
 block->add_dynamic_constraints( * dr , more );
 bool refused = false;
 try {
  s->compute();
  }
 catch( std::invalid_argument & e ) {
  refused = true;
  std::cout << "  " << e.what() << std::endl;
  }
 check( "quadratic row added to the cone: refused" , refused );

 // and so is the problem, until the row is removed
 check( "refused again" , ! solve( s , value ) );
 block->remove_dynamic_constraint( * dr , dr->begin() );
 check( "row removed: " + std::to_string( value ) ,
	solve( s , value ) && ( std::abs( value - 5 ) <= 1e-6 ) );

 block->unregister_Solver( s );
 delete s;
 delete block;
 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// a Variable that is not a column, in a quadratic row or in a cone, for
/// :MILPSolver \p name: \p step 0 has the row at the load, 1 adds it, 2
/// adds the cone

static int outside_refusal( const std::string & name , int step )
{
 // min y with y >= 0 in a sub-Block, with x = 2 of the father: y = 0
 auto father = new OwnBlock;
 auto child = new OwnBlock( father );
 father->add_nested_Block( child );
 auto x = new std::vector< ColVariable >( 1 );
 father->add_static_variable( * x , "x" );
 owned( father->get_static_variable_groups() , x );
 ( * x )[ 0 ].set_value( 2 );
 auto y = new std::vector< ColVariable >( 1 );
 ( * y )[ 0 ].set_type( ColVariable::kNonNegative , eNoMod );
 child->add_static_variable( * y , "y" );
 owned( child->get_static_variable_groups() , y );
 auto dr = new std::list< FRowConstraint >();
 child->add_dynamic_constraint( * dr , "row" );
 owned( child->get_dynamic_constraint_groups() , dr );
 auto dc = new std::list< SOConeConstraint >();
 child->add_dynamic_constraint( * dc , "cone" );
 owned( child->get_dynamic_constraint_groups() , dc );
 auto obj = new FRealObjective( child , new LinearFunction(
			     { { & ( * y )[ 0 ] , 1.0 } } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 child->set_objective( obj , eNoMod );

 // y + x^2 >= 5, i.e., y >= 1, or y >= || x ||
 std::list< FRowConstraint > row( 1 );
 row.front().set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
	     { & ( * y )[ 0 ] , 1.0 , 0.0 } , { & ( * x )[ 0 ] , 0.0 , 1.0 } } ) );
 row.front().set_lhs( 5 );
 row.front().set_rhs( Inf< double >() );
 std::list< SOConeConstraint > cone( 1 );
 cone.front().set_affine_map( { & ( * y )[ 0 ] , & ( * x )[ 0 ] } ,
			      { { 0 , 0 , 1 } , { 1 , 1 , 1 } } , 2 , {} ,
			      eNoMod );
 if( step == 0 )
  child->add_dynamic_constraints( * dr , row );

 const std::string what = name + ( step == 0 ? ", outside quadratic row" :
				   step == 1 ? ", outside quadratic row added" :
					       ", outside cone added" );
 int failures = 0;
 auto check = [ & ]( const std::string & s , bool ok ) {
  std::cout << what << ", " << s << ( ok ? " -> OK" : " -> KO" )
	    << std::endl;
  if( ! ok )
   ++failures;
  };
 auto s = Solver::new_Solver( name );
 s->set_par( Solver::intLogVerb , 0 );
 double value = 0;
 try {
  child->register_Solver( s );
  }
 catch( std::exception & ) {}  // a refusal of the load when attached
 if( step > 0 ) {
  // a back-end that does not solve the LP is skipped
  bool lp = false;
  try {
   lp = solve( s , value ) && ( std::abs( value ) <= 1e-6 );
   }
  catch( std::exception & ) {}
  if( ! lp ) {
   std::cout << what << ": does not solve the LP, skipped" << std::endl;
   child->unregister_Solver( s );
   delete s;
   row.clear();   // what is not given to the Block is over its x
   cone.clear();
   delete father;
   return( 0 );
   }
  if( step == 1 )
   child->add_dynamic_constraints( * dr , row );
  else
   child->add_dynamic_constraints( * dc , cone );
  }

 // refused, and so is the problem at the next compute(), until the row or
 // the cone is removed
 auto refused = [ & ]() {
  try {
   s->compute();
   }
  catch( std::invalid_argument & e ) {
   return( std::string( e.what() ) );
   }
  catch( std::exception & ) {}
  return( std::string() );
  };
 const auto first = refused();
 check( "refused: \"" + first + "\"" , ! first.empty() );
 const auto again = refused();
 check( "refused again: \"" + again + "\"" , ! again.empty() );
 if( step < 2 )
  child->remove_dynamic_constraint( * dr , dr->begin() );
 else
  child->remove_dynamic_constraint( * dc , dc->begin() );
 bool ok = false;
 try {
  ok = solve( s , value ) && ( std::abs( value ) <= 1e-6 );
  }
 catch( std::exception & ) {}
 check( "removed: " + std::to_string( value ) , ok );

 child->unregister_Solver( s );
 delete s;
 row.clear();   // what is not given to the Block is over its x
 cone.clear();
 delete father;
 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// the problem with a quadratic row of the file comment for :MILPSolver
/// \p name, which does not take quadratic rows

static int load_refusal( const std::string & name )
{
 Data d{ 1 , 1 , 0 , 4 , true };
 auto p = make_problem( d );
 auto s = Solver::new_Solver( name );
 s->set_par( Solver::intLogVerb , 0 );

 // a back-end that loads the problem when attached may refuse it there
 auto what = [ & ]( bool reg ) {
  try {
   if( reg )
    p.block->register_Solver( s );
   s->compute();
   }
  catch( std::exception & e ) {
   return( std::string( e.what() ) );
   }
  return( std::string() );
  };
 const auto first = what( true );
 const auto again = what( false );
 const bool ok = ( ! first.empty() ) && ( again == first );
 std::cout << name << ", quadratic row: refused \"" << first << "\", then \""
	   << again << "\"" << ( ok ? " -> OK" : " -> KO" ) << std::endl;

 try {
  p.block->unregister_Solver( s );
  }
 catch( std::exception & ) {}
 delete s;
 delete p.block;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/// a dynamic quadratic row added to an LP of :MILPSolver \p name, which
/// does not take quadratic rows

static int refusal( const std::string & name )
{
 // min - x_1 - x_2 with x in [ 0 , 10 ]: - 20
 auto block = new OwnBlock;
 auto x = new std::vector< ColVariable >( 2 );
 block->add_static_variable( * x , "x" );
 owned( block->get_static_variable_groups() , x );
 auto & box = * new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  box[ i ].set_variable( & ( * x )[ i ] );
  box[ i ].set_lhs( 0 );
  box[ i ].set_rhs( 10 );
  }
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );
 auto dr = new std::list< FRowConstraint >();
 block->add_dynamic_constraint( * dr , "row" );
 owned( block->get_dynamic_constraint_groups() , dr );
 auto obj = new FRealObjective( block , new LinearFunction(
	     { { & ( * x )[ 0 ] , -1.0 } , { & ( * x )[ 1 ] , -1.0 } } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 // a back-end that does not solve the LP, or not this one, is skipped
 auto s = Solver::new_Solver( name );
 s->set_par( Solver::intLogVerb , 0 );
 double v0 = 0;
 bool lp0 = false;
 try {
  block->register_Solver( s );
  lp0 = solve( s , v0 ) && ( std::abs( v0 + 20 ) <= 1e-3 * 20 );
  }
 catch( std::exception & ) {}
 if( ! lp0 ) {
  std::cout << name << ": does not solve the LP, skipped" << std::endl;
  try {
   block->unregister_Solver( s );
   }
  catch( std::exception & ) {}
  delete s;
  delete block;
  return( 0 );
  }

 int failures = 0;
 auto check = [ & ]( const std::string & step , bool ok ) {
  std::cout << name << ", " << step << ( ok ? " -> OK" : " -> KO" )
	    << std::endl;
  if( ! ok )
   ++failures;
  };
 auto lp = [ & ]( const std::string & step ) {
  double value = 0;
  const bool ok = solve( s , value ) &&
		  ( std::abs( value + 20 ) <= 1e-3 * 20 );
  check( step + ": " + std::to_string( value ) , ok );
  };
 auto what = []( Solver * t ) {
  try {
   t->compute();
   }
  catch( std::exception & e ) {
   return( std::string( e.what() ) );
   }
  return( std::string() );
  };
 // x_1^2 + x_2^2 <= 4 is added: the Modification is refused with the
 // message of the load
 std::list< FRowConstraint > more( 1 );
 more.front().set_function( new DQuadFunction( DQuadFunction::v_coeff_triple{
	     { & ( * x )[ 0 ] , 0.0 , 1.0 } , { & ( * x )[ 1 ] , 0.0 , 1.0 } } ) );
 more.front().set_lhs( - Inf< double >() );
 more.front().set_rhs( 4 );
 block->add_dynamic_constraints( * dr , more );
 bool refused = false;
 std::string why;
 try {
  s->compute();
  }
 catch( std::invalid_argument & e ) {
  refused = true;
  why = e.what();
  }
 catch( std::exception & e ) {
  why = e.what();
  }
 // a back-end that loads the problem when attached may refuse it there
 auto fresh = Solver::new_Solver( name );
 fresh->set_par( Solver::intLogVerb , 0 );
 std::string load;
 try {
  block->register_Solver( fresh );
  load = what( fresh );
  }
 catch( std::exception & e ) {
  load = e.what();
  }
 try {
  block->unregister_Solver( fresh );
  }
 catch( std::exception & ) {}
 delete fresh;
 check( "quadratic row added: \"" + why + "\"" ,
	refused && ( ! why.empty() ) && ( why == load ) );

 // and so is the problem, until the row is removed
 check( "refused again: \"" + what( s ) + "\"" , ! what( s ).empty() );
 block->remove_dynamic_constraint( * dr , dr->begin() );
 lp( "row removed" );

 block->unregister_Solver( s );
 delete s;
 delete block;
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 int failures = 0;

 for( const std::string name :
      { "CPXMILPSolver" , "GRBMILPSolver" , "MOSEKMILPSolver" ,
	"SCIPMILPSolver" } ) {
  if( ! Solver::has_Solver( name ) ) {
   std::cout << name << ": not in the factory, skipped" << std::endl;
   continue;
   }

  Data d{ 1 , 1 , 0 , 4 , true };
  auto p = make_problem( d );
  auto s = Solver::new_Solver( name );
  s->set_par( Solver::intLogVerb , 0 );
  p.block->register_Solver( s );

  double value , fresh;
  if( ! solve( s , value ) ) {
   std::cout << name << ": the first solve failed -> KO" << std::endl;
   ++failures;
   }
  else
   for( const std::string change : { "coefficients" , "side" , "variable" } ) {
    if( change == "coefficients" ) {
     d.q1 = 4;
     d.l1 = 1;
     p.f->modify_term( 0 , d.l1 , d.q1 );
     }
    else
     if( change == "side" ) {
      d.r = 9;
      p.row->set_rhs( d.r );
      }
     else {
      d.both = false;
      p.f->remove_variable( 1 );
      }

    const bool ok_after = solve( s , value );
    const bool ok_fresh = fresh_value( name , d , fresh );
    const bool ok = ok_after && ok_fresh &&
     ( std::abs( value - fresh ) <=
       1e-6 * std::max( 1.0 , std::abs( fresh ) ) );

    std::cout << name << ", change of the " << change << ": "
	      << value << " against " << fresh << " loaded anew"
	      << ( ok ? " -> OK" : " -> KO" ) << std::endl;
    if( ! ok )
     ++failures;
    }

  p.block->unregister_Solver( s );
  delete s;
  delete p.block;

  failures += dynamic_row( name );
  for( bool dyn : { false , true } ) {
   failures += ranged_row( name , false , dyn );
   failures += ranged_row( name , true , dyn );
   }
  }

 failures += cone_refusal();

 for( const std::string name :
      { "HiGHSMILPSolver" , "DAQPMILPSolver" , "QPOASESMILPSolver" ,
	"ClarabelMILPSolver" , "ProxQPMILPSolver" , "PIQPMILPSolver" ,
	"OSQPMILPSolver" , "QPMADMILPSolver" , "QuadProgMILPSolver" ,
	"HPIPMMILPSolver" , "PERMONMILPSolver" , "PIPSMILPSolver" ,
	"PDHCGMILPSolver" , "FASTQPAMILPSolver" } )
  if( Solver::has_Solver( name ) )
   failures += load_refusal( name ) + refusal( name );

 for( const std::string name :
      { "CPXMILPSolver" , "GRBMILPSolver" , "MOSEKMILPSolver" ,
	"SCIPMILPSolver" , "HiGHSMILPSolver" , "DAQPMILPSolver" ,
	"ClarabelMILPSolver" } )
  if( Solver::has_Solver( name ) )
   for( int step : { 0 , 1 , 2 } )
    failures += outside_refusal( name , step );

 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_quad_row_modify.cpp -------------------*/
/*--------------------------------------------------------------------------*/
