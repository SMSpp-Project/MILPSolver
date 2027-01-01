/*--------------------------------------------------------------------------*/
/*------------------------- File SCIPMILPSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the SCIPMILPSolver class.
 * 
 * \author Enrico Calandrini \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Niccolo' Iardella \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Enrico Calandrini, Antonio Frangioni,
 *                      Niccolo' Iardella, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <functional>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <iostream>
#include <map>
#include <unordered_set>
#include <utility>

#include <Eigen/SparseCholesky>

#include <LinearFunction.h>
#include <QuadFunction.h>

#include "SCIPMILPSolver.h"

#include <scip/scipdefplugins.h>
#include <scip/cons_linear.h>

#ifdef MILPSolver_DEBUG
 #define DEBUG_LOG( stuff ) std::cout << "[MILPSolver DEBUG] " << stuff
#else
 #define DEBUG_LOG( stuff )
#endif

// include the proper SCIP parameter mapping
#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( BOOST_PP_CAT( BOOST_PP_CAT( \
         BOOST_PP_CAT( SCIP , SCIP_VERSION_MAJOR ) , SCIP_VERSION_MINOR ) , \
         SCIP_VERSION_PATCH ) , _maps.h ) )

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

SMSpp_insert_in_factory_cpp_0( SCIPMILPSolver );

/*--------------------------------------------------------------------------*/

namespace {

/// erases from v the positions in the sorted del, in one pass
template< class V >
void erase_sorted( V & v , const std::vector< int > & del )
{
 std::size_t w = 0 , d = 0;
 for( std::size_t r = 0 ; r < v.size() ; ++r ) {
  if( ( d < del.size() ) && ( int( r ) == del[ d ] ) ) {
   ++d;
   continue;
   }
  v[ w++ ] = v[ r ];
  }
 v.resize( w );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS SCIPMILPSolver_CutOff ---------------------*/
/*--------------------------------------------------------------------------*/

/// the event handler that stops SCIP when a cutoff is reached
/** At each new incumbent and at each solved node, it asks the
 * SCIPMILPSolver whether its bounds have reached a cutoff [see
 * SCIPMILPSolver::cutoff_reached()], and if so it interrupts SCIP, whose
 * status is then SCIP_STATUS_USERINTERRUPT; it also gives the bounds to
 * the handlers of eProgress, if any [see SCIPMILPSolver::scip_progress()]. */

class SMSpp_di_unipi_it::SCIPMILPSolver_CutOff : public scip::ObjEventhdlr
{
 public:

 SCIPMILPSolver_CutOff( SCIP * scip , SCIPMILPSolver * solver )
  : ObjEventhdlr( scip , "SMSpp_cutoff" ,
                  "interrupts SCIP when a cutoff is reached" ) ,
    f_solver( solver ) {}

 SCIP_DECL_EVENTINIT( scip_init ) override {
  SCIP_CALL( SCIPcatchEvent( scip , f_events , eventhdlr , nullptr ,
                             nullptr ) );
  return( SCIP_OKAY );
  }

 SCIP_DECL_EVENTEXIT( scip_exit ) override {
  SCIP_CALL( SCIPdropEvent( scip , f_events , eventhdlr , nullptr , -1 ) );
  return( SCIP_OKAY );
  }

 SCIP_DECL_EVENTEXEC( scip_exec ) override {
  // the primal bound of SCIP is not yet that of the new incumbent
  const auto sol = ( SCIPeventGetType( event ) &
                     SCIP_EVENTTYPE_BESTSOLFOUND ) ?
                   SCIPeventGetSol( event ) : nullptr;
  // an exception (say, of a handler of eProgress) must not cross SCIP
  bool stop = false;
  try {
   if( f_solver->follows_progress() )
    f_solver->scip_progress( sol );
   stop = f_solver->cutoff_reached( sol );
   }
  catch( ... ) {
   f_solver->keep_cb_exception();
   return( SCIP_OKAY );
   }
  // with reoptimization a run interrupted in the presolve cannot be
  // resumed nor freed by SCIP, hence it is interrupted at the next node
  if( stop && ( ( ! f_solver->f_reopt_on ) ||
                ( SCIPgetStage( scip ) >= SCIP_STAGE_SOLVING ) ) )
   SCIP_CALL( SCIPinterruptSolve( scip ) );
  return( SCIP_OKAY );
  }

 private:

 static constexpr SCIP_EVENTTYPE f_events = SCIP_EVENTTYPE_BESTSOLFOUND |
                                            SCIP_EVENTTYPE_NODESOLVED;

 SCIPMILPSolver * f_solver;  ///< the SCIPMILPSolver it serves
 };

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

SCIPMILPSolver::SCIPMILPSolver() :
MILPRelaxationSolver() , f_callback_set( false ) , ComputeDuals( 0 ) ,
UpCutOff( Inf< double >() ) , LwCutOff( -Inf< double >() ) ,
f_cutoff_on( false )
{
 SCIP_CALL_ABORT( SCIPcreate( & scip ) );
 SCIP_CALL_ABORT( SCIPincludeDefaultPlugins( scip ) );

 // the cutoffs are checked at each new incumbent and each solved node
 SCIP_CALL_ABORT( SCIPincludeObjEventhdlr( scip ,
                                new SCIPMILPSolver_CutOff( scip , this ) ,
                                TRUE ) );

 // the presolve can fix a Variable at an infinite bound, e.g., a free one
 // that a deleted row has left with no constraint, and the solution goes in
 // the store with that infinite value; once rows on the Variable are added
 // back, the stored solution still passes the check, its activity being
 // infinite, and SCIP takes it for the optimal one: the store is asked to
 // keep finite solutions only [see get_dflt_int_par()]
 SCIP_CALL_ABORT( SCIPsetBoolParam( scip , "misc/finitesolutionstore" ,
                                    TRUE ) );
 }

/*--------------------------------------------------------------------------*/

SCIPMILPSolver::~SCIPMILPSolver()
{
 for( auto el : v_ConfigDB )
  delete el;

 drop_reopt_rows();
 leave_presolve();
 SCIPfree( & scip );

 // Free auxiliary structures
 vars.clear();
 cons.clear();
 qobj_pos.clear();
 }

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( what );

 drop_reopt_rows();
 leave_presolve();
 SCIP_CALL_ABORT( SCIPfreeProb( scip ) );
 f_kept = KeptSolution();
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::load_problem( void )
{
 MILPSolver::load_problem();

 vars.clear();
 cons.clear();
 f_kept = KeptSolution();

 qobj_pos.clear();

 obj_aux_con = nullptr;
 obj_cut_cons.clear();
 obj_eig_con = nullptr;

 // the constraint of the separation goes with the problem
 f_callback_set = false;

 drop_reopt_rows();
 leave_presolve();
 SCIP_CALL_ABORT( SCIPfreeProb( scip ) );
 SCIP_CALL_ABORT( SCIPcreateProbBasic( scip , prob_name.c_str() ) );

 // reoptimization is enabled, or disabled, before the problem is built,
 // only on the problems that it is meant for [see intReoptimize]
 f_reopt_on = reopt_wanted(
  std::any_of( q_objective.begin() , q_objective.end() ,
               []( double d ) { return( d != 0 ); } ) ||
  std::any_of( ndq_objective.begin() , ndq_objective.end() ,
               []( double d ) { return( d != 0 ); } ) );
 SCIP_CALL_ABORT( SCIPenableReoptimization( scip , f_reopt_on ) );
 f_reopt_obj.clear();
 f_reopt_obj_dirty = false;
 f_reopt_bounds.clear();
 f_reopt_sides.clear();

 // Set objective sense
 if( objsense == 1 )
  SCIP_CALL_ABORT( SCIPsetObjsense( scip , SCIP_OBJSENSE_MINIMIZE ) );
 else
  if( objsense == -1 )
   SCIP_CALL_ABORT( SCIPsetObjsense( scip , SCIP_OBJSENSE_MAXIMIZE ) );
  else
   SCIPABORT();

 // Add variables
 vars.resize( numcols );
 for( int i = 0 ; i < numcols ; ++i ) {

  SCIP_Real collb = ( lb[ i ] == -Inf< double >() ) ?
                    -SCIPinfinity( scip ) : lb[ i ];
  SCIP_Real colub = ( ub[ i ] == Inf< double >() ) ?
                    SCIPinfinity( scip ) : ub[ i ];

  SCIP_VARTYPE vartype;
  switch( xctype[ i ] ) {
   case( 'C' ): vartype = SCIP_VARTYPE_CONTINUOUS; break;
   case( 'B' ): vartype = SCIP_VARTYPE_BINARY;     break;
   case( 'I' ): vartype = SCIP_VARTYPE_INTEGER;    break;
   case( 'S' ):
   case( 'N' ):
   default:     SCIPABORT();
   }

  /* SCIP doesn't allow to declare binary variables with UB or LB
  *  not in [0,1] ( as it should be ... ). Thus, we have to check for
  *  this situation. */
 if( vartype == SCIP_VARTYPE_BINARY ) {
  if( collb < 0 )
    collb = 0;
  if( collb > 1 )
    collb = 1;
  if( colub < 0 )
    colub = 0;
  if( colub > 1 )
    colub = 1;
  }

  SCIP_VAR * var = nullptr;
  char * name = use_custom_names ? colname[ i ] : nullptr;
  SCIP_CALL_ABORT( SCIPcreateVarBasic( scip , & var , name , collb ,  colub ,
                                       objective[ i ] , vartype ) );
  SCIP_CALL_ABORT( SCIPaddVar( scip , var ) );
  vars[ i ] = var;
  SCIP_CALL_ABORT( SCIPreleaseVar( scip , & var ) );
  }

 // Separable quadratic problem
 bool is_sqp = std::any_of( q_objective.begin() ,
                           q_objective.end() ,
                           []( double d ) { return( d != 0 ); } );

 // General quadratic problem
 bool is_qp = std::any_of( ndq_objective.begin() ,
                           ndq_objective.end() ,
                           []( double d ) { return( d != 0 ); } );

 // Quadratic constrained problem
 bool is_qcp = ( numquadrows > 0 );

 // the matrix by rows, out of the one by columns of a problem with no
 // quadratic row, so that each row is created with all its coefficients
 std::vector< int > rbeg;
 std::vector< SCIP_VAR * > rvar;
 std::vector< double > rval;
 if( ! is_qcp ) {
  rbeg.assign( numrows + 1 , 0 );
  for( int c = 0 ; c < numcols ; ++c )
   for( int k = matbeg[ c ] ; k < matbeg[ c ] + matcnt[ c ] ; ++k )
    ++rbeg[ matind[ k ] + 1 ];
  for( int i = 0 ; i < numrows ; ++i )
   rbeg[ i + 1 ] += rbeg[ i ];
  rvar.resize( rbeg[ numrows ] );
  rval.resize( rbeg[ numrows ] );
  std::vector< int > next( rbeg.begin() , rbeg.end() - 1 );
  for( int c = 0 ; c < numcols ; ++c )
   for( int k = matbeg[ c ] ; k < matbeg[ c ] + matcnt[ c ] ; ++k ) {
    const int p = next[ matind[ k ] ]++;
    rvar[ p ] = vars[ c ];
    rval[ p ] = matval[ k ];
    }
  }

 // add constraints
 cons.resize( numrows );
 for( int i = 0 ; i < numrows ; ++i ) {
  SCIP_Real con_lhs = NAN;
  SCIP_Real con_rhs = NAN;

  switch( sense[ i ] ) {
   case( 'L' ): con_lhs = -SCIPinfinity( scip );
                con_rhs = rhs[ i ];
	        break;
   case( 'E' ): con_lhs = con_rhs = rhs[ i ];
                break;
   case( 'G' ): con_lhs = rhs[ i ];
                con_rhs = SCIPinfinity( scip );
	        break;
   case( 'R' ): con_lhs = con_rhs = rhs[ i ];
                // ranged row: rngval gives the signed extent of the
                // additional side, matching CPLEX/Gurobi semantics
                if( rngval[ i ] > 0 )
		 con_rhs += rngval[ i ];
		else
		 con_lhs += rngval[ i ];
   }

  SCIP_CONS * con = nullptr;
  char * name = use_custom_names ? rowname[ i ] : nullptr;
  if( ! is_qcp ) {
    // a linear constraint, with its row of the matrix
    SCIP_CALL_ABORT( SCIPcreateConsBasicLinear( scip , & con , name ,
                                                rbeg[ i + 1 ] - rbeg[ i ] ,
                                                rvar.data() + rbeg[ i ] ,
                                                rval.data() + rbeg[ i ] ,
                                                con_lhs , con_rhs ) );
  }
  //else if( q_part[ i ].nonZeros() == 0 ) {
  else if( q_part[ i ].empty() ) {
    // We are adding a linear constraint of a QCP model. The matrix
    // coefficient is grouped in MILPSolver by rows.
    std::vector< SCIP_VAR * > lidx;
    std::vector< double > lcoeff;

    generate_qcon_lincoeff( lidx , lcoeff , i ); // linear structures

    SCIP_CALL_ABORT( SCIPcreateConsBasicLinear( scip , & con , name ,
                                                lidx.size() ,
                                                lidx.data() , lcoeff.data() ,
                                                con_lhs , con_rhs ) );
  }
  else{
    // Quadratic constraint
    // Firstly, we have to retrieve SCIP variable index from the variable
    // pointer.
    // NOTE: SCIP only accepts non-zero coefficients
    std::vector< SCIP_VAR * > lidx;
    std::vector< SCIP_VAR * > qidx1;
    std::vector< SCIP_VAR * > qidx2;

    std::vector< double > lcoeff;
    std::vector< double > qcoeff;

    // Call specific function to generate the structures required
    generate_qcon_lincoeff( lidx , lcoeff , i ); // linear structures
    generate_qcon_matrix( qidx1 , qidx2 , qcoeff , i ); // quadratic structures

    #if SCIP_VERSION < 800
      SCIP_CALL_ABORT( SCIPcreateConsBasicQuadratic( scip , & con , name ,
                      lidx.size() , lidx.data() , lcoeff.data() ,
                      qidx1.size() , qidx1.data() , qidx2.data() ,
                      qcoeff.data() , con_lhs , con_rhs ) );
   #else
      SCIP_CALL_ABORT( SCIPcreateConsBasicQuadraticNonlinear( scip , & con ,
                      name , lidx.size() , lidx.data() , lcoeff.data() ,
                      qidx1.size() , qidx1.data() , qidx2.data() ,
                      qcoeff.data() , con_lhs , con_rhs ) );
   #endif
  }
  // Add constraint to SCIP
  SCIP_CALL_ABORT( SCIPaddCons( scip , con ) );
  cons[ i ] = con;
  SCIP_CALL_ABORT( SCIPreleaseCons( scip , & con ) );
  }

 // Add quadratic objective terms (if any)
 if( is_sqp || is_qp ) {
  /* Nonlinear objective functions are not supported by SCIP and must be 
  *  modeled as constraint function. Thus, a problem like min xQx is
  *  reformulated into min z  s.t. z >= xQx. */
  std::vector< SCIP_VAR * > qidx1;
  std::vector< SCIP_VAR * > qidx2;
  std::vector< double > qcoeff;

  // Call specific function to generate the structures required
  generate_qobj_matrix( qidx1 , qidx2 , qcoeff ); // quadratic structures

  // Add auxiliary variable
  SCIP_Real z_lb = - SCIPinfinity( scip );
  SCIP_Real z_ub = SCIPinfinity( scip ) ;

  SCIP_VARTYPE z_type = SCIP_VARTYPE_CONTINUOUS;

  SCIP_VAR * z = nullptr;
  SCIP_CALL_ABORT( SCIPcreateVarBasic( scip , & z , nullptr , 
                                z_lb  , z_ub , 1 , z_type ) );
  SCIP_CALL_ABORT( SCIPaddVar( scip , z ) );
  obj_aux_var = z;
  SCIP_CALL_ABORT( SCIPreleaseVar( scip , & z ) );

  // Add auxiliary constraints z >= xQx
  SCIP_Real con_lhs;
  SCIP_Real con_rhs;
  if( objsense == 1 ) {
    con_lhs = 0;
    con_rhs = SCIPinfinity( scip );
  }
  else{
    con_rhs = 0;
    con_lhs = -SCIPinfinity( scip );
  }
  SCIP_Real lincoef = 1;

  SCIP_CONS * con = nullptr;
  SCIP_VAR * linvar = obj_aux_var;
  std::string name = "aux_qobj_con";

  #if SCIP_VERSION < 800
    SCIP_CALL_ABORT( SCIPcreateConsBasicQuadratic( scip , & con ,
        name.c_str() , 1 , & linvar , & lincoef , qidx1.size() , qidx1.data() ,
        qidx2.data() , qcoeff.data() , con_lhs , con_rhs ) );
  #else
    SCIP_CALL_ABORT( SCIPcreateConsBasicQuadraticNonlinear( scip , & con ,
        name.c_str() , 1 , & linvar , & lincoef , qidx1.size() , qidx1.data() ,
        qidx2.data() , qcoeff.data() , con_lhs , con_rhs ) );
  #endif

  SCIP_CALL_ABORT( SCIPaddCons( scip , con ) );
  obj_aux_con = con;
  SCIP_CALL_ABORT( SCIPreleaseCons( scip , &con ) );
 }

 // whether the problem is convex is told SCIP before the next solve
 f_check_convex = true;

 // the base representation isn't needed anymore
 MILPSolver::clear_problem( 15 );

 }  // end( SCIPMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

double SCIPMILPSolver::get_problem_lb( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_lb( var );
 if( b == -Inf< double >() )
  b = -SCIPinfinity( scip );

 return( b );
 }

/*--------------------------------------------------------------------------*/

double SCIPMILPSolver::get_problem_ub( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_ub( var );
 if( b == Inf< double >() )
  b = SCIPinfinity( scip );

 return( b );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > SCIPMILPSolver::get_problem_bounds(
					      const ColVariable & var ) const
{
 auto ret = MILPSolver::get_problem_bounds( var );
 if( ret[ 0 ] == -Inf< double >() )
  ret[ 0 ] = -SCIPinfinity( scip );
 if( ret[ 1 ] == Inf< double >() )
  ret[ 1 ] = SCIPinfinity( scip );
 return( ret );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::set_objective_limit( double limit )
{
 // the objective limit of SCIP, which lacks the constant of the objective;
 // SCIP only lets it be tightened once the problem is transformed, hence
 // the transformed problem is freed, and the limit of before is given back
 // first if it is still to be [see f_objlimit_reset]; with the search kept
 // it may be moved either way in SCIP_STAGE_PRESOLVED, once the Objective
 // of the next solve is there
 restart_if_pending();
 if( keeps_search() ) {
  if( release_search() )
   flush_reopt_objective();
  restart_if_pending();
  }
 if( ( ! keeps_search() ) && SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
 if( f_objlimit_reset ) {
  SCIP_CALL_ABORT( SCIPsetObjlimit( scip , f_saved_objlimit ) );
  f_objlimit_reset = false;
  }
 const bool min = ( SCIPgetObjsense( scip ) == SCIP_OBJSENSE_MINIMIZE );
 const double saved = SCIPgetObjlimit( scip );
 const double lim = limit - constant_value;
 if( min ? ( lim >= saved ) : ( lim <= saved ) )
  return( false );
 f_saved_objlimit = saved;
 SCIP_CALL_ABORT( SCIPsetObjlimit( scip , lim ) );
 return( true );

 }  // end( SCIPMILPSolver::set_objective_limit )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::reset_objective_limit( void )
{
 // the transformed problem holds the solution, which is still to be read:
 // the limit is given back before the next solve [see guts_of_compute()]
 f_objlimit_reset = true;

 }  // end( SCIPMILPSolver::reset_objective_limit )

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::keeps_search( void ) const
{
 return( f_reopt_on && ( SCIPgetStage( scip ) != SCIP_STAGE_INIT ) &&
         ( SCIPgetNReoptRuns( scip ) > 0 ) );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::reopt_wanted( bool qobj ) const
{
 return( reoptimize && ( int_vars > 0 ) && ( relax_int_vars == 0 ) &&
         ( numquadrows == 0 ) && ( ! qobj ) && ( ! has_cones() ) &&
         ( ! ( CutSepPar & 4 ) ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::sync_reopt( void )
{
 if( SCIPgetStage( scip ) == SCIP_STAGE_INIT )  // the load decides
  return;

 const bool want = reopt_wanted( obj_aux_con != nullptr );
 if( want == f_reopt_on )
  return;

 // a run of SCIP is kept by a new problem only [see the class]
 if( keeps_search() ) {
  f_reset = true;
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
 SCIP_CALL_ABORT( SCIPenableReoptimization( scip , want ) );
 f_reopt_on = want;
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::leave_presolve( void )
{
 // SCIPfreeTransform() of a run stopped in the presolve with
 // reoptimization leaves the plugins of SCIP initialized, and the next
 // problem cannot be solved: SCIPfreeSolve() first gets it to
 // SCIP_STAGE_TRANSFORMED, which SCIPfreeTransform() leaves properly
 if( f_reopt_on && ( SCIPgetStage( scip ) == SCIP_STAGE_PRESOLVING ) )
  SCIP_CALL_ABORT( SCIPfreeSolve( scip , FALSE ) );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::release_search( void )
{
 // a run stopped in the presolve cannot be resumed [see leave_presolve()]
 const auto stage = SCIPgetStage( scip );
 if( stage == SCIP_STAGE_PRESOLVING ) {
  f_reset = true;
  return( false );
  }
 if( ( stage == SCIP_STAGE_SOLVING ) || ( stage == SCIP_STAGE_SOLVED ) )
  SCIP_CALL_ABORT( SCIPfreeReoptSolve( scip ) );

 if( SCIPgetStage( scip ) == SCIP_STAGE_PRESOLVED )
  return( true );

 f_reset = true;
 return( false );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::restrict_column( int j , double l , double u )
{
 if( f_reset )  // the problem is loaded again anyway
  return;

 // the bounds that SCIP has, those of the original problem unless a row
 // has restricted them since; a binary column is within [ 0 , 1 ]
 std::array< double , 2 > cur;
 if( auto it = f_reopt_bounds.find( j ) ; it != f_reopt_bounds.end() )
  cur = it->second;
 else
  cur = { SCIPvarGetLbOriginal( vars[ j ] ) ,
          SCIPvarGetUbOriginal( vars[ j ] ) };
 if( SCIPvarGetType( vars[ j ] ) == SCIP_VARTYPE_BINARY ) {
  l = std::max( l , 0.0 );
  u = std::min( u , 1.0 );
  }

 if( ( l < cur[ 0 ] ) || ( u > cur[ 1 ] ) ) {
  f_reset = true;
  return;
  }
 if( ( l == cur[ 0 ] ) && ( u == cur[ 1 ] ) )
  return;
 if( ! release_search() )
  return;

 // the global bounds of the columns are those of the first run in all the
 // following ones [see the class], hence a row
 char name[ 32 ];
 std::snprintf( name , sizeof( name ) , "reopt_x%d" , j );
 add_reopt_row( name , { vars[ j ] } , { 1.0 } , l , u , -1 );
 f_reopt_bounds[ j ] = { l , u };
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::restrict_row( int i , double l , double u )
{
 if( f_reset )  // the problem is loaded again anyway
  return;

 SCIP_CONS * row = cons[ i ];
 if( std::strcmp( SCIPconshdlrGetName( SCIPconsGetHdlr( row ) ) ,
                  "linear" ) ) {
  f_reset = true;
  return;
  }

 std::array< double , 2 > cur;
 if( auto it = f_reopt_sides.find( i ) ; it != f_reopt_sides.end() )
  cur = it->second;
 else
  cur = { SCIPgetLhsLinear( scip , row ) , SCIPgetRhsLinear( scip , row ) };

 if( ( l < cur[ 0 ] ) || ( u > cur[ 1 ] ) ) {
  f_reset = true;
  return;
  }
 if( ( l == cur[ 0 ] ) && ( u == cur[ 1 ] ) )
  return;
 if( ! release_search() )
  return;

 // the row is there with its old sides, which the copy makes tighter
 char name[ 32 ];
 std::snprintf( name , sizeof( name ) , "reopt_r%d" , i );
 const int n = SCIPgetNVarsLinear( scip , row );
 std::vector< SCIP_VAR * > var( SCIPgetVarsLinear( scip , row ) ,
                                SCIPgetVarsLinear( scip , row ) + n );
 std::vector< double > val( SCIPgetValsLinear( scip , row ) ,
                            SCIPgetValsLinear( scip , row ) + n );
 add_reopt_row( name , std::move( var ) , std::move( val ) , l , u , -1 );
 f_reopt_sides[ i ] = { l , u };
 }

/*--------------------------------------------------------------------------*/

SCIP_CONS * SCIPMILPSolver::add_reopt_row( const char * name ,
                                           std::vector< SCIP_VAR * > && var ,
                                           std::vector< double > && val ,
                                           double lhs , double rhs , int idx )
{
 SCIP_CONS * con = nullptr;
 SCIP_CALL_ABORT( SCIPcreateConsBasicLinear( scip , & con , name ,
                                             int( var.size() ) , var.data() ,
                                             val.data() , lhs , rhs ) );
 SCIP_CALL_ABORT( SCIPaddCons( scip , con ) );
 f_reopt_rows.push_back( { con , std::move( var ) , std::move( val ) , lhs ,
                           rhs , idx } );  // the reference of the creation
 return( con );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::renew_reopt_rows( void )
{
 if( SCIPgetStage( scip ) != SCIP_STAGE_PRESOLVED )
  return;

 for( auto & r : f_reopt_rows )
  if( SCIPconsIsDeleted( r.con ) || ( ! SCIPconsIsActive( r.con ) ) ) {
   SCIP_CONS * con = nullptr;
   SCIP_CALL_ABORT( SCIPcreateConsBasicLinear( scip , & con ,
                                               SCIPconsGetName( r.con ) ,
                                               int( r.var.size() ) ,
                                               r.var.data() , r.val.data() ,
                                               r.lhs , r.rhs ) );
   SCIP_CALL_ABORT( SCIPaddCons( scip , con ) );
   SCIP_CALL_ABORT( SCIPreleaseCons( scip , & r.con ) );
   r.con = con;
   if( r.idx >= 0 )
    cons[ r.idx ] = con;
   }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::drop_reopt_rows( void )
{
 for( auto & r : f_reopt_rows )
  SCIP_CALL_ABORT( SCIPreleaseCons( scip , & r.con ) );
 f_reopt_rows.clear();
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::fill_reopt_objective( void )
{
 if( f_reopt_obj.size() == vars.size() )
  return;
 f_reopt_obj.resize( vars.size() );
 for( std::size_t j = 0 ; j < vars.size() ; ++j )
  f_reopt_obj[ j ] = SCIPvarGetObj( vars[ j ] );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::flush_reopt_objective( void )
{
 if( ( ! f_reopt_obj_dirty ) || f_reset )
  return;
 if( ! release_search() )
  return;

 SCIP_CALL_ABORT( SCIPchgReoptObjective( scip ,
                                         ( objsense == -1 ) ?
                                         SCIP_OBJSENSE_MAXIMIZE :
                                         SCIP_OBJSENSE_MINIMIZE ,
                                         vars.data() , f_reopt_obj.data() ,
                                         int( vars.size() ) ) );
 f_reopt_obj_dirty = false;
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::restart_if_pending( void )
{
 if( ! f_reset )
  return;
 f_reset = false;

 // the costs written in the solver only are not those of the Block, which
 // the load reads [see MILPSolver::write_obj_coefs()]
 std::vector< double > obj;
 if( f_obj_written ) {
  fill_reopt_objective();
  obj = f_reopt_obj;
  }

 load_problem();

 if( f_obj_written ) {
  mod_clear();  // what they say is in the problem loaded
  set_linear_objective( obj );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::add_pending_starts( void )
{
 if( f_start_idx.empty() )
  return;

 auto idxs = std::move( f_start_idx );
 auto vals = std::move( f_start_val );
 f_start_idx.clear();
 f_start_val.clear();

 // a start that gives every column is a solution, which SCIP checks before
 // the search; a partial one is completed by a heuristic of SCIP, and is
 // only taken by the original problem, as a full one is without
 // reoptimization, while with it a full one is only taken by the
 // transformed problem: the partial ones go first
 std::vector< char > full( idxs.size() );
 for( std::size_t i = 0 ; i < idxs.size() ; ++i ) {
  std::vector< int > given( idxs[ i ] );
  std::sort( given.begin() , given.end() );
  given.erase( std::unique( given.begin() , given.end() ) , given.end() );
  full[ i ] = ( int( given.size() ) == numcols );
  }

 const auto add = [ & ]( std::size_t i ) {
  SCIP_SOL * newsol;
  if( full[ i ] )
   SCIP_CALL_ABORT( SCIPcreateOrigSol( scip , & newsol , nullptr ) );
  else
   SCIP_CALL_ABORT( SCIPcreatePartialSol( scip , & newsol , nullptr ) );
  for( std::size_t j = 0 ; j < idxs[ i ].size() ; ++j )
   SCIP_CALL_ABORT( SCIPsetSolVal( scip , newsol , vars[ idxs[ i ][ j ] ] ,
                                   vals[ i ][ j ] ) );
  SCIP_Bool stored;
  SCIP_CALL_ABORT( SCIPaddSolFree( scip , & newsol , & stored ) );
  };

 for( std::size_t i = 0 ; i < idxs.size() ; ++i )
  if( ! full[ i ] ) {
   if( keeps_search() )  // not taken: add_mip_starts() has asked a load
    continue;
   if( SCIPisTransformed( scip ) )
    SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
   add( i );
   }

 for( std::size_t i = 0 ; i < idxs.size() ; ++i )
  if( full[ i ] ) {
   if( f_reopt_on ) {
    if( keeps_search() ) {
     if( ! release_search() )
      return;
     }
    else
     if( ! SCIPisTransformed( scip ) )
      SCIP_CALL_ABORT( SCIPtransformProb( scip ) );
    }
   else
    if( SCIPisTransformed( scip ) )
     SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
   add( i );
   }
 }

/*--------------------------------------------------------------------------*/

int SCIPMILPSolver::guts_of_compute( void )
{
 // Note: locking, process_modifications() and the LP cut separation loop
 // (when intRelaxIntVars == 2) are all handled by MILPSolver::compute().
 // This method is only responsible for the actual SCIP call.

 // a load asked outside process_modifications(), and the reoptimization
 // that the problem as it is now wants, as long as no run is kept
 restart_if_pending();
 if( ! keeps_search() )
  sync_reopt();

 // the objective limit that set_objective_limit() gave to the previous
 // solve is given back, which needs the transformed problem gone, or, with
 // the search kept, SCIP_STAGE_PRESOLVED
 if( f_objlimit_reset ) {
  if( keeps_search() ) {
   if( release_search() )
    SCIP_CALL_ABORT( SCIPsetObjlimit( scip , f_saved_objlimit ) );
   }
  else {
   if( SCIPisTransformed( scip ) )
    SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
   SCIP_CALL_ABORT( SCIPsetObjlimit( scip , f_saved_objlimit ) );
   }
  f_objlimit_reset = false;
  }
 restart_if_pending();

 // if required, write the problem to file- - - - - - - - - - - - - - - - - -
 if( ! output_file.empty() ) {
  if( obj_aux_con != nullptr || numquadrows > 0 ) {
    // Print model in quadratic problems with SCIP could generate error unless
    // CIP extension is used
    auto pos = output_file.find( "." );
    std::string new_output_file = output_file.substr( 0 , pos + 1 );
    new_output_file.append( "cip" );
    SCIP_CALL_ABORT( SCIPwriteOrigProblem( scip , new_output_file.c_str() ,
                                           NULL , FALSE ) );
  }
  else
   if( keeps_search() )  // the original problem lacks the restrictions
    SCIP_CALL_ABORT( SCIPwriteTransProblem( scip , output_file.c_str() ,
                                            NULL , FALSE ) );
   else
    SCIP_CALL_ABORT( SCIPwriteOrigProblem( scip , output_file.c_str() , NULL ,
					 FALSE ) );
 }

 // the actual call to SCIP - - - - - - - - - - - - - - - - - - - - - - - - -

 // SCIP constraint handler for adding cuts and lazy constraints, only
 // installed for the MIP path, which is taken only if the model has integer
 // columns, i.e., with intRelaxIntVars == 0; with 1 or 2 the integer
 // Variable are loaded as continuous ones and int_vars is 0; with 2 it is
 // MILPSolver::compute() that runs the cut separation loop around this
 // method
 // the cutoffs stop only the solve of a MIP, as with the other :MILPSolver
 // [see SCIPMILPSolver_CutOff]
 const bool mip = ( int_vars > 0 ) && ( relax_int_vars != 2 );
 f_cutoff_on = mip && ( ( UpCutOff < Inf< double >() ) ||
                        ( LwCutOff > - Inf< double >() ) );

 if( mip && ( CutSepPar & 7 ) && ( ! f_callback_set ) ) {
  // the constraint handler of the separation has to be set; a constraint
  // is added to the original problem, which needs the transformed one gone,
  // and a new problem if a run is kept [see the class]
  if( keeps_search() ) {
   f_reset = true;
   restart_if_pending();
   }
  if( SCIPisTransformed( scip ) )
   SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

  // Initialize SCIP specific parameter to understand which checks must be
  //
  SCIP_Bool enforce  = FALSE;
  SCIP_Bool check    = FALSE;
  SCIP_Bool separate = FALSE;

  if( CutSepPar & 3 ) {  // we do user cut separation.
   separate = TRUE;
  }

  if( CutSepPar & 4 ){  // we do lazy constraint separation.
   enforce  = TRUE;
   check    = TRUE;
  }

  // Add the constraint handler, once for the life of SCIP
  if( ! SCIPfindConshdlr( scip , "SCIPMILPSolver_CBK" ) )
   SCIP_CALL_ABORT( SCIPincludeObjConshdlr( scip ,
                   new SCIPMILPSolver_CBK( scip , this , CutSepPar ),
                   TRUE ) );

  SCIP_CONS* cons; // constraint initialization

  // Now set the correct parameter based on the value of CutSepPar
  SCIP_CALL_ABORT( SCIPcreateSCIPMILPSolver_basiccb(
    scip,                     /**< SCIP data structure */
    &cons,                    /**< pointer to hold the created constraint */
    "MILPSolver_CBK",               /**< name of constraint */
    "SCIPMILPSolver_CBK", /**< name of constraint */
    vars,                     /**< active set of SCIP variables */
    separate,                 /**< Separte during LP processing (?) */
    enforce,                  /**< Enforce in Lazy Constraint */
    check                     /**< Check in Lazy Constraint */
    ) );

  SCIP_CALL_ABORT( SCIPaddCons( scip , cons ) );
  SCIP_CALL_ABORT( SCIPreleaseCons( scip , & cons ) );
  f_callback_set = true;
  }

 if( f_check_convex ) {
  set_assume_convex();
  f_check_convex = false;
  }

 // the Objective of a kept search, the rows that SCIP has deleted in the
 // last run, and the MIP starts
 if( keeps_search() ) {
  flush_reopt_objective();
  restart_if_pending();
  renew_reopt_rows();
  }
 add_pending_starts();

 // what free_workspace() kept is the solution of the previous solve
 f_kept.valid = false;

 // limits/time is dblMaxTime, the limit of the whole compute(): the solve
 // is given what is left of it [see MILPSolver::time_left()], the parameter
 // getting its value back after
 SCIP_Real own = 0;
 SCIP_CALL_ABORT( SCIPgetRealParam( scip , "limits/time" , & own ) );
 const bool lower = ( own < SCIPparamGetRealMax(
                              SCIPgetParam( scip , "limits/time" ) ) ) &&
                    ( time_left( own ) < own );
 if( lower )
  SCIP_CALL_ABORT( SCIPsetRealParam( scip , "limits/time" ,
                                     time_left( own ) ) );
 auto st = timed( ePhaseSolve , [ this ] { return( SCIPsolve( scip ) ); } );
 if( lower )
  SCIP_CALL_ABORT( SCIPsetRealParam( scip , "limits/time" , own ) );

 // a run that has failed, or that has not reached the tree (solved or
 // stopped in the presolve), cannot be resumed by reoptimization, whose
 // data SCIP has only in part: the next compute() has a new problem
 if( f_reopt_on && ( ( st != SCIP_OKAY ) ||
		     ( ( SCIPgetStage( scip ) != SCIP_STAGE_SOLVING ) &&
		       ( SCIPgetStage( scip ) != SCIP_STAGE_SOLVED ) ) ||
		     ( SCIPgetNNodes( scip ) == 0 ) ) )
  f_reset = true;

 // an exception of a callback, kept there, is thrown again here; the
 // interrupted solve is not to be resumed by the next one, which with a
 // kept search needs a new problem [see the class]
 if( f_cb_failed.exchange( false ) ) {
  if( keeps_search() )
   f_reset = true;
  drop_reopt_rows();
  leave_presolve();
  SCIPfreeTransform( scip );
  std::rethrow_exception( std::exchange( f_cb_exception , nullptr ) );
  }

 // a solve that SCIP could not carry out (say, out of memory, which SCIP
 // has said already) leaves neither a status nor a problem to read
 if( st != SCIP_OKAY ) {
  std::cerr << "SCIPMILPSolver::guts_of_compute: warning: SCIPsolve() "
	    << "failed with SCIP error " << int( st ) << ", the model was "
	    << "not solved" << std::endl;
  return( sol_status = kError );
  }

 // the LP iterations of the solve, if it got as far as solving LPs
 if( ( SCIPgetStage( scip ) >= SCIP_STAGE_PRESOLVED ) &&
     ( SCIPgetStage( scip ) <= SCIP_STAGE_SOLVED ) )
  elapsed_iter += long( SCIPgetNLPIterations( scip ) );

 // decode SCIP exit status - - - - - - - - - - - - - - - - - - - - - - - - -
 switch( SCIPgetStatus( scip ) ) {
  case( SCIP_STATUS_OPTIMAL ):
  case( SCIP_STATUS_GAPLIMIT ):
  case( SCIP_STATUS_SOLLIMIT ):   sol_status = kOK; break;
  case( SCIP_STATUS_INFEASIBLE ): sol_status = kInfeasible; break;
  case( SCIP_STATUS_NODELIMIT ):  sol_status = kStopIter;   break;
  case( SCIP_STATUS_TIMELIMIT ):  sol_status = kStopTime;   break;
  case( SCIP_STATUS_INFORUNBD ):
  case( SCIP_STATUS_UNBOUNDED ):  sol_status = kUnbounded;  break;
  case( SCIP_STATUS_USERINTERRUPT ):
   // interrupted, by SCIPMILPSolver_CutOff when a cutoff is reached, which
   // MILPSolver::compute() then turns into kCutOff
   sol_status = kError;
   break;
  default:
   sol_status = kError + int( SCIPgetStatus( scip ) );
  }

 // with intFreeWorkspace, an optimal LP does without the transformed
 // problem until the next solve, which builds it again in any case; a
 // quadratic Objective is the constraint obj_aux_con, the arrays of the
 // base being freed at load
 if( free_ws && ( SCIPgetStatus( scip ) == SCIP_STATUS_OPTIMAL ) &&
     ( int_vars == 0 ) &&
     ( numquadrows == 0 ) && ( ! obj_aux_con ) )
  free_workspace();

 return( sol_status );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::free_workspace( void )
{
 KeptSolution kept;
 kept.status = SCIPgetStatus( scip );
 kept.primalbound = SCIPgetPrimalbound( scip );
 kept.dualbound = SCIPgetDualbound( scip );
 kept.nodes = SCIPgetNTotalNodes( scip );

 if( SCIP_SOL * sol = SCIPgetBestSol( scip ) ) {
  kept.x.resize( numcols );
  if( SCIPgetSolVals( scip , sol , numcols , vars.data() , kept.x.data() )
      != SCIP_OKAY )
   return;  // a solution that cannot be read whole is left in SCIP
  kept.has_sol = true;
  }

 // the duals, read whatever intComputeDuals says, with whether SCIP says
 // they are available, which has_dual_solution() and get_dual_solution()
 // check
 {
  kept.dual_available = SCIPisDualSolAvailable( scip , FALSE );
  kept.pi.resize( numrows );
  kept.dj.resize( numcols );
  kept.has_duals = true;
  for( int i = 0 ; ( i < numrows ) && kept.has_duals ; ++i )
   if( SCIPgetDualSolVal( scip , cons[ i ] , & kept.pi[ i ] , nullptr )
       != SCIP_OKAY )
    kept.has_duals = false;
  if( kept.has_duals )
   for( int j = 0 ; j < numcols ; ++j )
    kept.dj[ j ] = SCIPgetVarRedcost( scip , vars[ j ] );
  else
   return;  // duals that cannot be read whole are left in SCIP
  }

 if( SCIPfreeTransform( scip ) != SCIP_OKAY )
  return;

 f_kept = std::move( kept );
 f_kept.valid = true;

 }  // end( SCIPMILPSolver::free_workspace )

/*--------------------------------------------------------------------------*/

// a bound of SCIP plus the constant c, SCIP's infinity (a finite number,
// which a caller would take for a bound) being the infinite one

static Solver::OFValue scip_bound( SCIP * scip , double b , double c )
{
 if( SCIPisInfinity( scip , b ) )
  return( Inf< Solver::OFValue >() );
 if( SCIPisInfinity( scip , - b ) )
  return( - Inf< Solver::OFValue >() );
 return( b + c );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::scip_progress( SCIP_SOL * sol )
{
 progress( scip_bound( scip , sol ? SCIPgetSolOrigObj( scip , sol )
                                  : SCIPgetPrimalbound( scip ) ,
                       constant_value ) ,
           scip_bound( scip , SCIPgetDualbound( scip ) , constant_value ) ,
           long( SCIPgetNNodes( scip ) ) );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::cutoff_reached( SCIP_SOL * sol )
{
 if( ! f_cutoff_on )
  return( false );

 const auto pb = scip_bound( scip , sol ? SCIPgetSolOrigObj( scip , sol )
                                        : SCIPgetPrimalbound( scip ) ,
                             constant_value );
 const auto db = scip_bound( scip , SCIPgetDualbound( scip ) ,
                             constant_value );
 const bool min = ( SCIPgetObjsense( scip ) == SCIP_OBJSENSE_MINIMIZE );

 const bool reached = ( ( min ? db : pb ) >= UpCutOff ) ||
                      ( ( min ? pb : db ) <= LwCutOff );
 if( reached )
  f_cutoff_stop = true;
 return( reached );

 }  // end( SCIPMILPSolver::cutoff_reached )

/*--------------------------------------------------------------------------*/

Solver::OFValue SCIPMILPSolver::get_lb( void )
{
 OFValue lower_bound = constant_value;

 switch( SCIPgetObjsense( scip ) ) {
  case( SCIP_OBJSENSE_MINIMIZE ):
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): lower_bound = Inf< OFValue >();  break;
    default:
     lower_bound = scip_bound( scip , f_kept.valid ? f_kept.dualbound
                                                : SCIPgetDualbound( scip ) ,
                               lower_bound );
    }
   break;
  case( SCIP_OBJSENSE_MAXIMIZE ):
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = Inf< OFValue >();  break;
    case( kInfeasible ): lower_bound = -Inf< OFValue >(); break;
    default:
     lower_bound = scip_bound( scip , f_kept.valid ? f_kept.primalbound
                                                : SCIPgetPrimalbound( scip ) ,
                               lower_bound );
    }
   break;
  default:
   throw( std::runtime_error(
              "SCIPMILPSolver::get_lb: Objective type not yet defined" ) );
  }

 return( safe_bound_or( lower_bound , true ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue SCIPMILPSolver::get_ub( void )
{
 OFValue upper_bound = constant_value;

 switch( SCIPgetObjsense( scip ) ) {
  case( SCIP_OBJSENSE_MINIMIZE ):
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): upper_bound = Inf< OFValue >();  break;
    default:
     upper_bound = scip_bound( scip , f_kept.valid ? f_kept.primalbound
                                                : SCIPgetPrimalbound( scip ) ,
                               upper_bound );
    }
   break;

  case( SCIP_OBJSENSE_MAXIMIZE ):
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = Inf< OFValue >();  break;
    case( kInfeasible ): upper_bound = -Inf< OFValue >(); break;
    default:
     upper_bound = scip_bound( scip , f_kept.valid ? f_kept.dualbound
                                                : SCIPgetDualbound( scip ) ,
                               upper_bound );
    }
   break;

  default:
   throw( std::runtime_error(
              "SCIPMILPSolver::get_ub: Objective type not yet defined" ) );
  }

 return( safe_bound_or( upper_bound , false ) );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 switch( sol_status ) {
  case( kOK ):
  case( kCutOff ):
  case( kUnbounded ): return( true );
  }

 return( false );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::is_var_feasible( void )
{
 return( sol_status != kInfeasible );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue SCIPMILPSolver::get_var_value( void )
{
 switch( SCIPgetObjsense( scip ) ) {
  case( SCIP_OBJSENSE_MINIMIZE ): return( get_ub() );
  case( SCIP_OBJSENSE_MAXIMIZE ): return( get_lb() );
  default:
   throw( std::runtime_error(
              "SCIPMILPSolver::get_var_value: "
              "Objective type not yet defined" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::get_col_solution( std::vector< double > & x )
{
 PhaseTimer timer( *this , ePhaseSolution );
 x.clear();
 if( f_kept.valid ) {
  if( f_kept.has_sol )
   x = f_kept.x;
  zero_backend_cols( x );  // the columns of the back-end
  return;
  }

 SCIP_SOL * sol = SCIPgetBestSol( scip );
 if( ! sol )
  return;

 x.resize( numcols );
 SCIP_RETCODE status = SCIPgetSolVals( scip , sol , numcols ,
				       vars.data() , x.data() );
 if( status != SCIP_OKAY )
  throw( std::runtime_error(
             "SCIPMILPSolver::get_col_solution: "
             "unable to get the SCIP solution values" ) );

 zero_backend_cols( x );  // the columns of the back-end
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 std::vector< double > x;
 get_col_solution( x );
 MILPSolver::write_var_solution( x , solc );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::has_var_direction( void )
{
 // a quadratic objective (through the constraint of its auxiliary
 // variable) or quadratic rows are nonlinear constraints of SCIP, whose ray
 // is then that of the LP relaxation, where they are outer approximated,
 // and need not be a ray of the problem
 auto hdlr = SCIPfindConshdlr( scip , "nonlinear" );
 if( hdlr && ( SCIPconshdlrGetNConss( hdlr ) > 0 ) )
  return( false );

 return( SCIPhasPrimalRay( scip ) );
}

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::get_var_direction( Configuration * dirc )
{
 std::vector< double > x( numcols , 0 );
 for( int i = 0 ; i < numcols ; ++i )
  x[ i ] = SCIPgetPrimalRayVal( scip , vars[ i ] );

 MILPSolver::write_var_solution( x , dirc );
}

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 SCIP_Bool has_dual_solution;

 // Get verbosity of the  Solver
 int verb;
 SCIP_CALL_ABORT( SCIPgetIntParam( scip , "display/verblevel" , & verb ) );

 bool print = FALSE;
 if( verb > 4 )
  print = TRUE;

 // a MIP solved as such has no dual solution, whatever intComputeDuals is
 if( ( int_vars > 0 ) && ( relax_int_vars == 0 ) )
  return( false );

 if( ComputeDuals == 0 )
  throw( std::runtime_error(
             "SCIPMILPSolver::has_dual_solution: "
             "to retrieve dual values you must specify the "
             "intComputeDuals parameter" ) );

 has_dual_solution = f_kept.valid ? f_kept.dual_available
                                   : SCIPisDualSolAvailable( scip , print );
 
 if( has_dual_solution )
   return( true );
 else
   return( false );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::is_dual_feasible( void )
{
 // The contract of is_dual_feasible() is to tell whether the CURRENT
 // solution maintained by the solver (the one accessible during a
 // callback) is provably dual-feasible. SCIP has no API equivalent to
 // CPLEX's CPXsolninfo for this query, so the only safe answer is a
 // conservative `false`: any attempt to derive dual-feasibility from
 // the global status code would conflate primal feasibility with dual
 // feasibility, which is unsound.
 return( false );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ComputeDuals == 0 )
  throw( std::runtime_error(
             "SCIPMILPSolver::get_dual_solution: "
             "to retrieve dual values you must specify the "
             "intComputeDuals parameter" ) );

 if( ! ( f_kept.valid ? f_kept.dual_available
                      : SCIPisDualSolAvailable( scip , FALSE ) ) )
  throw( std::logic_error( "SCIPMILPSolver::get_dual_solution: "
                           "no dual solution available" ) );

 if( f_kept.valid ) {
  if( f_kept.has_duals ) {
   auto pi = f_kept.pi;
   auto dj = f_kept.dj;
   MILPSolver::write_dual_solution( pi , dj , solc );
   }
  return;
  }

 std::vector< SCIP_Real > pi( numrows , 0 );
 std::vector< SCIP_Real > dj( numcols , 0 );

 if( numrows > 0 )
  for( int i = 0 ; i < numrows ; ++i )
   SCIP_CALL_ABORT( SCIPgetDualSolVal( scip , cons[ i ] , & pi[ i ] , NULL) );

 for( int j = 0 ; j < numcols ; ++j )
  dj[ j ] = SCIPgetVarRedcost( scip , vars[ j ] );
  
 // Call the method of the base class
 MILPSolver::write_dual_solution( pi , dj , solc );
}

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::is_linear_cons( int i ) const
{
 return( std::strcmp( SCIPconshdlrGetName( SCIPconsGetHdlr( cons[ i ] ) ) ,
                      "linear" ) == 0 );
 }

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::has_dual_direction( void )
{
 /* The Farkas certificate is the dual solution of the infeasible LP, and it
  * only exists if the infeasibility was proved by the LP: if the presolve
  * found it first, or if the problem is a MILP whose infeasibility comes
  * from the branching, SCIP has nothing to give. A certificate is a nonzero
  * vector, so this is what it is recognised by; only the linear rows have
  * one [see is_linear_cons()]. */

 if( ( SCIPgetStage( scip ) != SCIP_STAGE_SOLVED ) ||
     ( SCIPgetStatus( scip ) != SCIP_STATUS_INFEASIBLE ) )
  return( false );

 for( int i = 0 ; i < numrows ; ++i )
  if( is_linear_cons( i ) && SCIPgetDualfarkasLinear( scip , cons[ i ] ) )
   return( true );

 return( false );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::get_dual_direction( Configuration * dirc )
{
 std::vector< double > y( numrows , 0 );
 std::vector< double > dj( numcols , 0 );

 // the Farkas certificate y is such that y' A x >= y' b holds for no x,
 // with y[ i ] <= 0 for a <= constraint and y[ i ] >= 0 for a >= one, which
 // is the sign convention of the other :MILPSolver; SCIP has the opposite
 // one, whence the sign; a row that is not linear, e.g., a quadratic one,
 // has none of its own, and 0

 for( int i = 0 ; i < numrows ; ++i )
  if( is_linear_cons( i ) )
   y[ i ] = - SCIPgetDualfarkasLinear( scip , cons[ i ] );

 for( int j = 0 ; j < numcols ; ++j ) {
  const double fj = SCIPgetVarFarkasCoef( scip , vars[ j ] );
  dj[ j ] = ( fj == SCIP_INVALID ) ? 0 : - fj;
  }

 // SCIP offers the certificate one row at a time and no scalar with it, so
 // the value the dual objective takes along the direction is left unset and
 // has_dual_direction_value() reports that this Solver does not have it

 // Call the method of the base class
 MILPSolver::write_dual_solution( y , dj , dirc , true );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::write_lp( const std::string & filename )
{
 SCIP_CALL_ABORT( SCIPwriteOrigProblem( scip , filename.c_str() ,
                                        "mps" , FALSE ) );
 }

/*--------------------------------------------------------------------------*/

int SCIPMILPSolver::get_nodes( void ) const
{
 return( int( f_kept.valid ? f_kept.nodes : SCIPgetNTotalNodes( scip ) ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::var_modification( const VariableMod * mod )
{
 // call the method of MILPSolver to update dictionaries (and nothing else)
 MILPSolver::var_modification( mod );

 auto var = static_cast< ColVariable * >( mod->variable() );
 int idx = index_of_variable( var );

 // with the search kept, a fixing and a tighter bound are rows, anything
 // else a new problem [see the class]
 if( keeps_search() ) {
  if( ColVariable::is_integer( mod->old_state() ) !=
      ColVariable::is_integer( mod->new_state() ) )
   f_reset = true;
  else
   if( idx < Inf< int >() ) {
    if( var->is_fixed() )
     restrict_column( idx , var->get_value() , var->get_value() );
    else {
     const auto bd = SCIPMILPSolver::get_problem_bounds( *var );
     restrict_column( idx , bd[ 0 ] , bd[ 1 ] );
     }
    }
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 if( idx == Inf< int >() )  // the variable is no longer there (?)
  return;

 // read old variable type
 SCIP_VARTYPE oldtype = SCIPvarGetType( vars[ idx ] );
 SCIP_Bool infeas = FALSE;

  // react to changes in the integrality - - - - - - - - - - - - - - - - - - -
 if( ColVariable::is_integer( mod->old_state() ) !=
     ColVariable::is_integer( mod->new_state() ) ) {

  // construct new variable type
  SCIP_VARTYPE new_ctype;
  if( var->is_integer() && ( ! relax_int_vars ) ) {
   if( var->is_unitary() && var->is_positive() )
    new_ctype = SCIP_VARTYPE_BINARY; // Binary
   else
    new_ctype = SCIP_VARTYPE_INTEGER; // Integer
   }
  else
   new_ctype = SCIP_VARTYPE_CONTINUOUS;  // Continuous

  SCIP_CALL_ABORT( SCIPchgVarType( scip , vars[ idx ] ,
                                   new_ctype , & infeas ) );
  assert( ! infeas );
  }   // end( if( new integrality != old integrality ) )

 // react to fix / unfix- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( var->is_fixed() ) {  // fix the variable
  SCIP_Bool fixed = 0;
  SCIP_CALL_ABORT( SCIPfixVar( scip , vars[ idx ] , var->get_value() ,
			       & infeas , & fixed ) );
  assert( fixed );
  }
 else{
  auto bd = SCIPMILPSolver::get_problem_bounds( *var );

  if( SCIPvarGetLbOriginal( vars[ idx ] ) != bd[ 0 ] )
    SCIP_CALL_ABORT( SCIPchgVarLb( scip , vars[ idx ] , bd[ 0 ] ) );

  if( SCIPvarGetUbOriginal( vars[ idx ] ) != bd[ 1 ] )
    SCIP_CALL_ABORT( SCIPchgVarUb( scip , vars[ idx ] , bd[ 1 ] ) );
  }

 }  // end( SCIPMILPSolver::var_modification )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::objective_modification( const ObjectiveMod * mod )
{
 // call the method of MILPSolver to update sense direction
 MILPSolver::objective_modification( mod );

 /* ObjectiveMod class does not include any modification types except
  * for eSetMin and eSetMax.
  * To change OF coefficients, a FunctionMod must be used. */

 if( ( mod->type() != ObjectiveMod::eSetMin ) &&
     ( mod->type() != ObjectiveMod::eSetMax ) )
  throw( std::invalid_argument(
              "SCIPMILPSolver: invalid type of ObjectiveMod" ) );

 // with the search kept, the sense goes with the Objective of the next
 // solve [see flush_reopt_objective()]
 if( keeps_search() ) {
  if( obj_aux_con )
   f_reset = true;
  else {
   fill_reopt_objective();
   f_reopt_obj_dirty = true;
   }
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 switch( mod->type() ) {
  case( ObjectiveMod::eSetMin ):
   SCIP_CALL_ABORT( SCIPsetObjsense( scip , SCIP_OBJSENSE_MINIMIZE ) );
   break;

  case( ObjectiveMod::eSetMax ):
   SCIP_CALL_ABORT( SCIPsetObjsense( scip , SCIP_OBJSENSE_MAXIMIZE ) );
   break;

  default:
   throw( std::invalid_argument(
              "SCIPMILPSolver: invalid type of ObjectiveMod" ) );
  }

 // z >= x'Qx in a minimization, z <= x'Qx in a maximization [see
 // load_problem()]
 if( obj_aux_con &&
     ( ( objsense == 1 ) != bool( SCIPisInfinity( scip ,
                                  SCIPgetRhsNonlinear( obj_aux_con ) ) ) ) ) {
  if( objsense == 1 ) {
   SCIP_CALL_ABORT( SCIPchgRhsNonlinear( scip , obj_aux_con ,
                                         SCIPinfinity( scip ) ) );
   SCIP_CALL_ABORT( SCIPchgLhsNonlinear( scip , obj_aux_con , 0 ) );
   }
  else {
   SCIP_CALL_ABORT( SCIPchgLhsNonlinear( scip , obj_aux_con ,
                                         - SCIPinfinity( scip ) ) );
   SCIP_CALL_ABORT( SCIPchgRhsNonlinear( scip , obj_aux_con , 0 ) );
   }
  f_check_convex = true;
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::const_modification( const ConstraintMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::const_modification( mod );

 auto con = memo_cast< const FRowConstraint * >(mod->constraint());
 if( ! con )  // this should not happen
  return;     // but in case, nothing to do

 RowConstraint::RHSValue con_lhs = NAN;
 RowConstraint::RHSValue con_rhs = NAN;

 auto idx = index_of_constraint( con );

 // with the search kept, tighter sides are a copy of the row, a relaxed
 // row a new problem [see the class]
 if( keeps_search() ) {
  if( mod->type() == ConstraintMod::eRelaxConst )
   f_reset = true;
  else
   if( idx < Inf< int >() )
    restrict_row( idx , con->get_lhs() == -Inf< double >() ?
                        -SCIPinfinity( scip ) : con->get_lhs() ,
                  con->get_rhs() == Inf< double >() ?
                  SCIPinfinity( scip ) : con->get_rhs() );
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 if( idx == Inf< int >() )  // the Constraint is no longer there (?)
  return;                   // nothing to do
 
 SCIP_CONS * scip_con = cons[ idx ];

 switch( mod->type() ) {
  case( ConstraintMod::eRelaxConst ):
   // In order to relax the constraint all we do is transform it
   // into an inequality with RHS equal to infinity
   SCIP_CALL_ABORT( SCIPchgLhsLinear( scip , scip_con ,
				      -SCIPinfinity( scip ) ) );
   SCIP_CALL_ABORT( SCIPchgRhsLinear( scip , scip_con ,
				      SCIPinfinity( scip ) ) );
   break;

  case( ConstraintMod::eEnforceConst ):
  case( RowConstraintMod::eChgLHS ):
  case( RowConstraintMod::eChgRHS ):
  case( RowConstraintMod::eChgBTS ):
   // In order to enforce a relaxed constraint all we need to do is
   // reverse the process of relaxing it, by changing the sense and
   // the rhs back to the original form of the constraint
   // Moreover, for the way the LP vectors are built, handling
   // LHS/RHS/BTS cases separately is not worth it.

   con_lhs = con->get_lhs() == -Inf< double >() ?
             -SCIPinfinity( scip ) : con->get_lhs();
   con_rhs = con->get_rhs() == Inf< double >() ?
             SCIPinfinity( scip ) : con->get_rhs();

   SCIP_CALL_ABORT( SCIPchgLhsLinear( scip , scip_con , con_lhs ) );
   SCIP_CALL_ABORT( SCIPchgRhsLinear( scip , scip_con , con_rhs ) );
   break;

  default:
   throw( std::invalid_argument(
              "SCIPMILPSolver: invalid type of ObjectiveMod" ) );
  }
 }  // end( SCIPMILPSolver::const_modification )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::bound_modification( const OneVarConstraintMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::bound_modification( mod );

 /* The same ColVariable can have more active OneVarConstraints,
  * so each time we modify one of them we have to check if LHS and RHS
  * of the Variable change. */

 auto con = static_cast< OneVarConstraint * >( mod->constraint() );
 auto var = static_cast< ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 // a fixed Variable has its bounds used to fix it [see var_modification()],
 // hence a change of the bounds is ignored, the fixed value winning until
 // the Variable is unfixed, which gives it back the bounds of that moment
 if( var->is_fixed() )
  return;

 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the ColVariable has been removed
  return;                   // is strange, but there is nothing to do

 // with the search kept, tighter bounds are a row [see the class]
 if( keeps_search() ) {
  const auto bd = SCIPMILPSolver::get_problem_bounds( *var );
  restrict_column( idx , bd[ 0 ] , bd[ 1 ] );
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 auto scip_var = vars[ idx ];

 switch( mod->type() ) {
  case( RowConstraintMod::eChgLHS ): {
   SCIP_Real lb = SCIPMILPSolver::get_problem_lb( *var );
   SCIP_VARTYPE type = SCIPvarGetType	(	scip_var );
   SCIP_Bool inf;
   if( ( type == SCIP_VARTYPE_BINARY ) && ( lb != 0 ) ) {
    /* During presolving, an integer variable whose bound changes to {0,1} 
    *  is upgraded by SCIP to a binary variable. Thus, here we assume that 
    *  we are changing bound for a previously declared integer variable,
    *  which SCIP automatically changed into binary. */
    SCIP_VARTYPE newtype = SCIP_VARTYPE_INTEGER;
    SCIP_Bool inf;
    SCIP_CALL_ABORT( SCIPchgVarType( scip , scip_var , 
                        newtype , &inf ) );
    }

   SCIP_CALL_ABORT( SCIPchgVarLb( scip , scip_var , lb ) );
   break;
   }

  case( RowConstraintMod::eChgRHS ): {
   SCIP_Real ub = SCIPMILPSolver::get_problem_ub( *var );
   SCIP_VARTYPE type = SCIPvarGetType	(	scip_var );
   if( ( type == SCIP_VARTYPE_BINARY ) && ( ub != 1 ) ) {
    /* During presolving, an integer variable whose bound changes to {0,1} 
    *  is upgraded by SCIP to a binary variable. Thus, here we assume that 
    *  we are changing bound for a previously declared integer variable,
    *  which SCIP automatically changed into binary. */
    SCIP_VARTYPE newtype = SCIP_VARTYPE_INTEGER;
    SCIP_Bool inf;
    SCIP_CALL_ABORT( SCIPchgVarType( scip , scip_var , 
                      newtype , &inf ) );
    }

   SCIP_CALL_ABORT( SCIPchgVarUb( scip , scip_var , ub ) );
   break;
   }

  case( RowConstraintMod::eChgBTS ): {
   auto bd = SCIPMILPSolver::get_problem_bounds( *var );
   SCIP_VARTYPE type = SCIPvarGetType	(	scip_var );
   if( ( type == SCIP_VARTYPE_BINARY ) &&
       ( ( bd[ 0 ] != 0 ) || ( bd[ 1 ] != 1 ) ) ) {
    /* During presolving, an integer variable whose bound changes to {0,1} 
    *  is upgraded by SCIP to a binary variable. Thus, here we assume that 
    *  we are changing bound for a previously declared integer variable,
    *  which SCIP automatically changed into binary. */
    SCIP_VARTYPE newtype = SCIP_VARTYPE_INTEGER;
    SCIP_Bool inf;
    SCIP_CALL_ABORT( SCIPchgVarType( scip , scip_var , 
                      newtype , &inf ) );
    }

   SCIP_CALL_ABORT( SCIPchgVarLb( scip , scip_var , bd[ 0 ] ) );
   SCIP_CALL_ABORT( SCIPchgVarUb( scip , scip_var , bd[ 1 ] ) );
   break;
   }

  default:
   throw( std::invalid_argument(
              "SCIPMILPSolver::bound_modification: "
              "invalid type of OneVarConstraintMod" ) );
  }
 }  // end( SCIPMILPSolver::bound_modification )

/*--------------------------------------------------------------------------*/

bool SCIPMILPSolver::write_col_bounds( const ColVariable & var )
{
 auto idx = index_of_variable( & var );
 if( idx == Inf< int >() )
  return( false );
 if( var.is_fixed() )  // the fixed value wins [see var_modification()]
  return( true );
 auto bd = SCIPMILPSolver::get_problem_bounds( var );
 if( keeps_search() ) {  // a row, or a new problem [see the class]
  restrict_column( idx , bd[ 0 ] , bd[ 1 ] );
  return( true );
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
 auto scip_var = vars[ idx ];
 // a column that SCIP has made binary is integer again if the bounds are
 // not { 0 , 1 } [see bound_modification()]
 if( ( SCIPvarGetType( scip_var ) == SCIP_VARTYPE_BINARY ) &&
     ( ( bd[ 0 ] != 0 ) || ( bd[ 1 ] != 1 ) ) ) {
  SCIP_Bool inf;
  SCIP_CALL_ABORT( SCIPchgVarType( scip , scip_var , SCIP_VARTYPE_INTEGER ,
				   & inf ) );
  }
 SCIP_CALL_ABORT( SCIPchgVarLb( scip , scip_var , bd[ 0 ] ) );
 SCIP_CALL_ABORT( SCIPchgVarUb( scip , scip_var , bd[ 1 ] ) );
 return( true );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::objective_function_modification( const FunctionMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::objective_function_modification( mod );

 auto f = mod->function();
 const double w = objective_weight( f );

 // with the search kept, the linear costs go with the Objective of the next
 // solve [see flush_reopt_objective()] and the constant stays here, anything
 // else is a new problem [see the class]
 if( keeps_search() ) {
  auto modl = memo_cast< const C05FunctionModLin * >( mod );
  auto modc = memo_cast< const C05FunctionMod * >( mod );
  if( modl && ( memo_cast< const LinearFunction * >( f ) ||
                memo_cast< const DQuadFunction * >( f ) ) &&
      ( memo_cast< const C05FunctionModLinRngd * >( modl ) ||
        memo_cast< const C05FunctionModLinSbst * >( modl ) ) ) {
   fill_reopt_objective();
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
    if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() )
     f_reopt_obj[ vidx ] += w * modl->delta()[ i ];
    }
   f_reopt_obj_dirty = true;
   }
  else
   if( modc && ( ! modl ) &&
       ( modc->type() == C05FunctionMod::NothingChanged ) &&
       std::isfinite( modc->shift() ) &&
       ( std::abs( modc->shift() ) < FunctionMod::INFshift ) )
    constant_value += w * modc->shift();
   else
    f_reset = true;
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 // f_check_convex is set only where a quadratic coefficient changes [see
 // chg_qobj_coef() and create_new_qobj()]

 // C05FunctionModLin - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto modl = memo_cast< const C05FunctionModLin * >( mod ) ) {

  if( memo_cast< const LinearFunction * >( f ) ) {
   // Linear objective function

   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
                "SCIPMILPSolver: unknown type of C05FunctionModLinRngd" ) );

   // we exploit the delta() vector of C05FunctionModLin, giving the difference
   // between the new and the old value of the linear coefficient, to update
   // the objective values without having to recompute them: since they are
   // (potentially) a sum of terms, recomputing them would require fetching
   // back all the terms, while the delta() can just be applied to the sum.
   // NOTE: in SCIPMILPSolver, we can use the SCIP function SCIPaddVarObj()
   // to simply add the delta() coefficient to the previous objective value of
   // a variable (i.e. no need of retrieveing the old one).
   // Apply queued deltas even if a later Modification has already removed
   // the Variable from the live Function.
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );

    if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() ) {
     // Update new coefficient
     SCIP_CALL_ABORT( SCIPaddVarObj( scip , vars[ vidx ] ,
                                     w * modl->delta()[ i ] ) );
     }
   }
   return;
   
  }

  if( memo_cast< const DQuadFunction * >( f ) ) {
   // quadratic objective function

   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
                "SCIPMILPSolver: unknown type of C05FunctionModLinRngd" ) );

   // we exploit the delta() vector of C05FunctionModLin, giving the difference
   // between the new and the old value of the linear coefficient, to update
   // the objective values without having to recompute them: since they are
   // (potentially) a sum of terms, recomputing them would require fetching
   // back all the terms, while the delta() can just be applied to the sum,
   // every one in queue order, also that of a Variable that a later
   // Modification has removed from the Function.
   // NOTE: in SCIPMILPSolver, we can use the SCIP function SCIPaddVarObj()
   // to simply add the delta() coefficient to the previous objective value of
   // a variable (i.e. no need of retrieveing the old one).
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );

    if( int vidx = index_of_variable( var ) ; vidx < Inf< int >() )
     SCIP_CALL_ABORT( SCIPaddVarObj( scip , vars[ vidx ] ,
                                     w * modl->delta()[ i ] ) );
    }
   return;
   
  }

  // This should never happen
  throw( std::invalid_argument(
             "SCIPMILPSolver::objective_function_modification: "
             "unknown type of Objective Function" ) );
  }

 // C05FunctionMod- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto modl = memo_cast< const C05FunctionMod * >( mod ) ) {

  if( modl->type() == C05FunctionMod::NothingChanged ) {

   const auto shift = modl->shift();

   if( ( shift == FunctionMod::INFshift ) ||
       ( shift == - FunctionMod::INFshift ) ||
       ( std::isnan( shift ) ) )
    throw( std::logic_error(
               "SCIPMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Objective Function" ) );

   constant_value += w * shift;
   return;
   }

  auto qf = memo_cast< const QuadFunction * >( f );
  auto dqf = memo_cast< const DQuadFunction * >( f );
  if( ( ! qf ) && ( ! dqf ) )
    throw( std::logic_error(
               "SCIPMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Linear Objective" ) );

  // Select correct quadratic function
  auto fqf = ( qf ) ? qf : dqf;

  // the terms of a quadratic part that does not exist yet, which is
  // created with all of them at the end [see create_new_qobj()]
  std::vector< SCIP_VAR * > qvar1;
  std::vector< SCIP_VAR * > qvar2;
  std::vector< double > qcoeffs;

  // the coefficient of v^2 in the sum of obj_aux_con is minus the change
  // of that of the Objective [see generate_qobj_matrix()]
  const auto diagonal = [ & ]( SCIP_VAR * v , double delta ) {
   if( obj_aux_con )
    chg_qobj_coef( v , v , - delta , true );
   else
    if( delta != 0 ) {
     qvar1.push_back( v );
     qvar2.push_back( v );
     qcoeffs.push_back( - delta );
     }
   };

  // we exploit the delta() vector of DQuadFunctionModRngd and
  // DQuadFunctionModSbst, giving the difference between the new and the
  // old value of both linear and quadratic coefficient, to update the
  // objective values without having to recompute them: since they are
  // (potentially) a sum of terms, recomputing them would require fetching
  // back all the terms, while the delta() can just be applied to the sum;
  // every delta is applied in queue order, also that of a Variable that a
  // later Modification still in the queue has removed from the Function,
  // whose removal takes away the coefficients it has then
  const auto apply = [ & ]( const auto & mod_vars ,
                            const auto & delta_coeff ) {
   auto dcoeffit = delta_coeff.begin();
   for( auto v : mod_vars ) {
    auto vidx = index_of_variable( static_cast< const ColVariable * >( v ) );
    if( vidx < Inf< int >() ) {
     SCIP_CALL_ABORT( SCIPaddVarObj( scip , vars[ vidx ] ,
                                     w * std::get< 0 >( *dcoeffit ) ) );
     diagonal( vars[ vidx ] , w * std::get< 1 >( *dcoeffit ) );
     }
    ++dcoeffit;
    }
   if( ! qvar1.empty() )
    create_new_qobj( qvar1 , qvar2 , qcoeffs );
   };

  if( auto modlr = memo_cast< const DQuadFunctionModRngd * >( modl ) ) {
   apply( modlr->vars() , modlr->delta() );
   return;
   }

  if( auto modls = memo_cast< const DQuadFunctionModSbst * >( modl ) ) {
   apply( modls->vars() , modls->delta() );
   return;
   }

  if( auto modlq = memo_cast< const QuadFunctionModSbst * >( modl ) ) {
   // the delta() of QuadFunctionModSbst is the change of the coefficient of
   // the one term x_i x_j that it is about
   Subset idxs = fqf->map_index( modlq->vars() , modlq->subset() );
   if( idxs.size() != 2 )
    throw( std::logic_error(
               "SCIPMILPSolver::objective_function_modification: "
               "expected single coefficient Modification in "
               "QuadFunctionModSbst" ) );

   const auto & mod_vars = modlq->vars();
   const int idx1 = index_of_variable(
			 static_cast< const ColVariable * >( mod_vars[ 0 ] ) );
   const int idx2 = index_of_variable(
			 static_cast< const ColVariable * >( mod_vars[ 1 ] ) );
   if( ( idx1 < Inf< int >() ) && ( idx2 < Inf< int >() ) )
    chg_qobj_coef( vars[ idx1 ] , vars[ idx2 ] , - w * modlq->delta() ,
                   true );
   return;
   }

  throw( std::logic_error(
             "SCIPMILPSolver::objective_function_modification: "
             "unknown type of *QuadFunctionMod*" ) );
 }

 // Fallback method - Update all costs
 // --------------------------------------------------------------------------
 // reload_objective( f );

 }  // end( SCIPMILPSolver::objective_function_modification )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_linear_objective( const std::vector< double > & obj )
{
 // with the search kept, the costs go with the Objective of the next solve
 if( keeps_search() ) {
  fill_reopt_objective();
  for( std::size_t j = 0 ; j < obj.size() ; ++j )
   f_reopt_obj[ j ] = obj[ j ];
  f_reopt_obj_dirty = true;
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 for( std::size_t j = 0 ; j < obj.size() ; ++j )
  if( SCIPvarGetObj( vars[ j ] ) != obj[ j ] ) {
   SCIP_CALL_ABORT( SCIPchgVarObj( scip , vars[ j ] , obj[ j ] ) );
   f_check_convex = true;  // the cut of the objective changes
   }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_reserved_coefs( const std::vector< int > & rows ,
					 const std::vector< int > & cols ,
					 const std::vector< double > & vals )
{
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
 for( std::size_t k = 0 ; k < rows.size() ; ++k )
  SCIP_CALL_ABORT( SCIPchgCoefLinear( scip , cons[ rows[ k ] ] ,
				      vars[ cols[ k ] ] , vals[ k ] ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_reserved_rhs( const std::vector< int > & rows ,
				       const std::vector< double > & rhs )
{
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
 for( std::size_t k = 0 ; k < rows.size() ; ++k )
  SCIP_CALL_ABORT( SCIPchgRhsLinear( scip , cons[ rows[ k ] ] ,
				     rhs[ k ] == Inf< double >() ?
				     SCIPinfinity( scip ) : rhs[ k ] ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_reserved_col_bounds( const std::vector< int > & cols ,
					      const std::vector< double > & lb ,
					      const std::vector< double > & ub )
{
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
 for( std::size_t k = 0 ; k < cols.size() ; ++k ) {
  SCIP_CALL_ABORT( SCIPchgVarLb( scip , vars[ cols[ k ] ] ,
				 lb[ k ] == -Inf< double >() ?
				 -SCIPinfinity( scip ) : lb[ k ] ) );
  SCIP_CALL_ABORT( SCIPchgVarUb( scip , vars[ cols[ k ] ] ,
				 ub[ k ] == Inf< double >() ?
				 SCIPinfinity( scip ) : ub[ k ] ) );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_quadratic_objective( const std::vector< int > & cols ,
                                     const std::vector< double > & vals )
{
 // with the search kept, a quadratic Objective is a new problem
 if( keeps_search() ) {
  if( std::any_of( vals.begin() , vals.end() ,
                   []( double v ) { return( v != 0 ); } ) )
   f_reset = true;
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 // the coefficient of x_j^2 in the sum of obj_aux_con is minus that of the
 // Objective [see generate_qobj_matrix()]; with no quadratic part yet, it
 // is created with all the terms that are not 0
 if( obj_aux_con ) {
  for( std::size_t i = 0 ; i < cols.size() ; ++i )
   chg_qobj_coef( vars[ cols[ i ] ] , vars[ cols[ i ] ] , - vals[ i ] ,
                  false );
  return;
  }

 std::vector< SCIP_VAR * > qvar;
 std::vector< double > qcoeff;
 for( std::size_t i = 0 ; i < cols.size() ; ++i )
  if( vals[ i ] != 0 ) {
   qvar.push_back( vars[ cols[ i ] ] );
   qcoeff.push_back( - vals[ i ] );
   }
 if( ! qvar.empty() ) {
  auto qvar2 = qvar;
  create_new_qobj( qvar , qvar2 , qcoeff );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_matrix_coefficients(
		       const std::vector< const FRowConstraint * > & rows ,
		       const std::vector< int > & cols ,
		       const std::vector< double > & vals )
{
 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 for( std::size_t i = 0 ; i < rows.size() ; ++i ) {
  const auto row = index_of_constraint( rows[ i ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there
   continue;
  SCIP_CALL_ABORT( SCIPchgCoefLinear( scip , cons[ row ] , vars[ cols[ i ] ] ,
                                      vals[ i ] ) );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::constraint_function_modification(
						    const FunctionMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::constraint_function_modification( mod );

 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 auto lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )
  return;

 auto cidx = index_of_constraint( con );
 if( cidx == Inf< int >() )  // the Constraint is no longer there (?)
  return;                    // nothing to do
 
 SCIP_CONS * scip_con = cons[ cidx ];

 auto modl = memo_cast< const C05FunctionModLin * >( mod );
 if( ! modl )
  throw( std::logic_error(
             "SCIPMILPSolver: "
             "unexpected *C05FunctionModLin* from FRowConstraint" ) );

 Subset idxs;
 if( auto modlr = memo_cast< const C05FunctionModLinRngd * >( modl ) )
  idxs = lf->map_index( modl->vars() , modlr->range() );
 else
  if( auto modls = memo_cast< const C05FunctionModLinSbst * >( modl ) )
   idxs = lf->map_index( modl->vars() , modls->subset() );
  else
   throw( std::logic_error(
              "SCIPMILPSolver::constraint_function_modification: "
              "unknown type of C05FunctionModLinRngd" ) );

 auto idxit = idxs.begin();
 auto & cp = lf->get_v_var();

 for( auto v :  modl->vars() )
  if( auto idx = *(idxit++) ; idx < Inf< Index >() ) {
   SCIP_Real new_coeff = cp[ idx ].second *
                         constraints_weight( cp[ idx ].first , con );
   auto var_idx = index_of_variable( static_cast< const ColVariable * >( v ) );
   SCIP_CALL_ABORT( SCIPchgCoefLinear( scip , scip_con , vars[ var_idx ] ,
				       new_coeff ) );
   }

 // Fallback method - Reload all coefficients
 // --------------------------------------------------------------------------
 /*for( auto el : lf->get_v_var() )
  if( auto idx = index_of_variable( el.first ) ; idx < Inf< int >() )
   SCIP_CALL_ABORT( SCIPchgCoefLinear( scip , scip_con , vars[ idx ] ,
				       el.second ) );*/
  
 }  // end( SCIPMILPSolver::constraint_function_modification )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::objective_fvars_modification(
						const FunctionModVars * mod )
{
 // this is called in response to Variable being added to / removed from the
 // Objective; however, note that all Variable are supposed to exist at the
 // time this is called, so index_of_variable() is always correct

 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::objective_fvars_modification( mod );

 auto nv = mod->vars().size();
 if( ! nv )
  return;

 // check the modification type
 if( ( ! memo_cast< const LinearFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const DQuadFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const QuadFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "SCIPMILPSolver::objective_fvars_modification: "
             "this type of FunctionModVars is not handled" ) );

 // the cut of the objective changes [see set_assume_convex()]
 if( obj_aux_con )
  f_check_convex = true;

 auto f = mod->function();
 const double w = objective_weight( f );
 auto nav = f->get_num_active_var();

 // while changing the coefficients, we have to be careful about the fact
 // that Modification are managed asynchronously with the model changes
 // although the added/removed Variable do exist in the internal data
 // structure of [ SCIP ]MILPSolver since the Modification are managed
 // strictly in arrival order, they may no longer exist in the model;
 // more to the point, they may no longer be active in the LinearFunction
 
 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 if( memo_cast< const LinearFunction * >( f ) ) {
  // Linear objective function modification

  // Addition coefficients and removal deltas refer to the issuing Function
  // only. Apply them to the total cost in arrival order, without consulting
  // the current active Variables of the Function.
  const Function::Vec_FunctionValue * delta = nullptr;
  if( mod->added() ) {
   auto modl = memo_cast< const LinearFunctionModVarsAddd * >( mod );
   if( ! modl )
    throw( std::invalid_argument(
               "SCIPMILPSolver: invalid LinearFunction addition" ) );
   delta = & modl->coeff();
   }
  else if( auto modr =
            memo_cast< const C05FunctionModVarsRngd * >( mod ) ) {
   if( modr->has_linear_delta() )
    delta = & modr->linear_delta();
   }
  else if( auto mods =
            memo_cast< const C05FunctionModVarsSbst * >( mod ) ) {
   if( mods->has_linear_delta() )
    delta = & mods->linear_delta();
   }

  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
   auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );

   if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
    SCIP_VAR * scip_var = vars[ idx ];
    if( ! delta ) {
     // Legacy removals without a delta keep the previous zeroing behaviour.
     SCIP_CALL_ABORT( SCIPchgVarObj( scip , scip_var , 0.0 ) );
     continue;
     }

    const double oldval = SCIPvarGetObj( scip_var );
    const double change = w * ( *delta )[ i ];
    double newval = oldval + change;
    if( ! mod->added() ) {
     const double scale = std::max( { 1.0 , std::abs( oldval ) ,
                                     std::abs( change ) } );
     if( std::isfinite( newval ) &&
         ( std::abs( newval ) <= obj_removal_tol * scale ) )
      newval = 0.0;
     }
    SCIP_CALL_ABORT( SCIPchgVarObj( scip , scip_var , newval ) );
    }
   }

  return;
  }

 // a Variable leaving a quadratic Objective loses the coefficients that
 // the Function of mod gives it [see removal_deltas()], keeping those of
 // the other Objective, or, when mod does not carry them, takes those of
 // the objective as it is [see objective_coefficients()]; the term v*v
 // stays in the sum of obj_aux_con, where it is found if v comes back, and
 // the terms x_i x_j with i != j are left as they are, the Modification
 // only reaching the diagonal
 const auto remove_vars = [ & ]( void ) {
  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
   auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
   if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
    const auto d = removal_deltas( mod , i );
    if( std::isnan( d[ 0 ] ) || std::isnan( d[ 1 ] ) ) {
     const auto c = objective_coefficients( * var );
     SCIP_CALL_ABORT( SCIPchgVarObj( scip , vars[ idx ] , c[ 0 ] ) );
     chg_qobj_coef( vars[ idx ] , vars[ idx ] , - c[ 1 ] , false );
     continue;
     }
    const double oldval = SCIPvarGetObj( vars[ idx ] );
    double newval = oldval + d[ 0 ];
    if( std::abs( newval ) <= obj_removal_tol *
                              std::max( { 1.0 , std::abs( oldval ) ,
                                          std::abs( d[ 0 ] ) } ) )
     newval = 0;
    SCIP_CALL_ABORT( SCIPchgVarObj( scip , vars[ idx ] , newval ) );
    if( d[ 1 ] != 0 )
     chg_qobj_coef( vars[ idx ] , vars[ idx ] , - d[ 1 ] , true );
    }
   }
  };

 if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
  // Quadratic objective function modification

  // Firstly check if we are simply removing variables
  if( ! mod->added() ) {
   remove_vars();
   return;
   }

  auto modq =
   memo_cast< const SMSpp_di_unipi_it::QuadFunctionModVarsAddd * >( mod );
  if( ! modq )
   // This should never happen
   throw( std::invalid_argument(
              "SCIPMILPSolver::objective_fvars_modification: "
              "unexpected type of Objective Function Modification" ) );

  // we exploit the od_terms() vector of QuadFunctionModVarsAddd, giving the
  // sum between the new and the old value of the quadratic coefficient, to
  // update the objective values without having to recompute them: since
  // they are (potentially) a sum of terms, recomputing them would require
  // fetching back all the terms, while the coeff() can just be applied to
  // the sum; the coefficient in obj_aux_con is minus that of the Objective
  // [see generate_qobj_matrix()]
  for( const auto & t : modq->od_terms() ) {
   auto var1 = qf->get_active_var( std::get< 0 >( t ) );
   auto var2 = qf->get_active_var( std::get< 1 >( t ) );
   const int idx1 = index_of_variable(
				 static_cast< const ColVariable * >( var1 ) );
   const int idx2 = index_of_variable(
				 static_cast< const ColVariable * >( var2 ) );
   if( ( idx1 < Inf< int >() ) && ( idx2 < Inf< int >() ) )
    chg_qobj_coef( vars[ idx1 ] , vars[ idx2 ] , - w * std::get< 2 >( t ) ,
                   true );
   }
  // Here we don't need any return, as we know that any QuadFunction
  // derives from a DQuadFunction
  }

 if( memo_cast< const DQuadFunction * >( f ) ) {
  // Separable quadratic objective function modification

  // Firstly check if we are simply removing variables
  if( ! mod->added() ) {
   remove_vars();
   return;
   }

  auto modq =
   memo_cast< const SMSpp_di_unipi_it::DQuadFunctionModVarsAddd * >( mod );
  if( ! modq )
   // This should never happen
   throw( std::invalid_argument(
              "SCIPMILPSolver::objective_fvars_modification: "
              "unexpected type of Objective Function Modification" ) );

  // we exploit the coeff() vector of DQuadFunctionModVarsAddd, giving the
  // sum between the new and the old value of both the linear and quadratic
  // coefficient, to update the objective values without having to
  // recompute them: since they are (potentially) a sum of terms,
  // recomputing them would require fetching back all the terms, while the
  // coeff() can just be applied to the sum
  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
   auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
   if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
    // added to the coefficient of the other Objective that have the
    // Variable [see objective_coefficients()]
    SCIP_CALL_ABORT( SCIPchgVarObj( scip , vars[ idx ] ,
				    SCIPvarGetObj( vars[ idx ] ) +
				    w * modq->coeff()[ i ].first ) );
    chg_qobj_coef( vars[ idx ] , vars[ idx ] ,
                   - w * modq->coeff()[ i ].second , true );
    }
   }
  return;
  }
 
 // This should never happen
 throw( std::invalid_argument(
            "SCIPMILPSolver::objective_fvars_modification: "
            "unknown type of Objective Function" ) );

 }  // end( SCIPMILPSolver::objective_fvars_modification )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::constraint_fvars_modification(
						const FunctionModVars * mod )
{
 // this is called in response to Variable being added to / removed from the
 // Constraint; however, note that all Variable are supposed to exist at the
 // time this is called, so index_of_variable() is always correct

 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::constraint_fvars_modification( mod );

 auto * lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 // check the modification type
 if( ( ! memo_cast< const C05FunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "SCIPMILPSolver::constraint_fvars_modification: "
             "this type of FunctionModVars is not handled" ) );

 auto con = memo_cast< FRowConstraint * >( lf->get_Observer() );
 if( ! con )
  return;

 auto cidx = index_of_constraint( con );
 if( cidx == Inf< int >() )  // the Constraint is no longer there (?)
  return;                   // nothing to do

 SCIP_CONS * scip_con = cons[ cidx ];

 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 auto nav = lf->get_num_active_var();
 for( auto v : mod->vars() ) {
  auto var = static_cast< const ColVariable * >( v );
  if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() ) {
    SCIP_VAR * scip_var = vars[ vidx ];
    if( mod->added() ) {
     auto idx = lf->is_active( var );
     SCIP_CALL_ABORT( SCIPaddCoefLinear( scip , scip_con , scip_var ,
                                         idx < nav ?
                                         lf->get_coefficient( idx ) *
                                         constraints_weight( var , con ) :
                                         0 ) );
     }
    else
     SCIP_CALL_ABORT( SCIPdelCoefLinear( scip , scip_con , scip_var ) );
   }
  }
 }  // end( SCIPMILPSolver::constraint_fvars_modification )

/*----------------------------------------------------------------------------

void SCIPMILPSolver::dynamic_modification( const BlockModAD * mod )
{
 MILPSolver::dynamic_modification( mod );
 }

----------------------------------------------------------------------------*/

void SCIPMILPSolver::add_dynamic_constraint( const FRowConstraint * con )
{
 add_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::add_dynamic_constraints(
                         const std::vector< const FRowConstraint * > & rows )
{
 if( rows.empty() )
  return;

 for( auto * con : rows )
  if( auto f = con->get_function() ;
      f && ( ! memo_cast< const LinearFunction * >( f ) ) &&
      ( ! is_quad_function( f ) ) )
   throw( std::invalid_argument(
             "SCIPMILPSolver::add_dynamic_constraints: the FRowConstraint "
             "is neither linear nor quadratic" ) );

 // call the method of MILPSolver to update the dictionaries (only), for
 // all the rows at once
 register_dynamic_constraints( rows );

 // SCIP wants a freshly-transformed problem before any structural
 // change; if the model has already been transformed, release the
 // transformed copy first; with the search kept, the rows go to the
 // presolved problem instead, a quadratic one being a new problem [see the
 // class]
 if( keeps_search() ) {
  for( auto * con : rows )
   if( con->get_function() && is_quad_function( con->get_function() ) ) {
    f_reset = true;
    return;
    }
  if( ! release_search() )
   return;
  }
 else
  if( SCIPisTransformed( scip ) )
   SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 // each row is created with all its coefficients, an empty one if it has
 // no Function, so that cons keeps one entry for each row; a quadratic row
 // is a quadratic nonlinear constraint, as at the load, unless its
 // quadratic part is empty
 cons.reserve( cons.size() + rows.size() );
 std::vector< SCIP_VAR * > rvar , qvar1 , qvar2;
 std::vector< double > rval , qval;
 std::vector< int > lind;
 for( auto * con : rows ) {
  rvar.clear();
  rval.clear();
  qvar1.clear();
  qvar2.clear();
  qval.clear();
  if( auto lf = memo_cast< const LinearFunction * >( con->get_function() ) )
   for( auto & el : lf->get_v_var() )
    if( auto idx = index_of_variable( el.first ) ; idx < Inf< int >() ) {
     rvar.push_back( vars[ idx ] );
     rval.push_back( el.second * constraints_weight( el.first , con ) );
     }
  if( con->get_function() && is_quad_function( con->get_function() ) ) {
   std::map< mat_indices , double > q;
   read_quad_row( *con , lind , rval , q );
   for( auto j : lind )
    rvar.push_back( vars[ j ] );
   for( const auto & [ jk , v ] : q ) {
    qvar1.push_back( vars[ jk.first ] );
    qvar2.push_back( vars[ jk.second ] );
    qval.push_back( v );
    }
   }

  const SCIP_Real con_lhs = con->get_lhs() == -Inf< double >() ?
                            -SCIPinfinity( scip ) : con->get_lhs();
  const SCIP_Real con_rhs = con->get_rhs() ==  Inf< double >() ?
                             SCIPinfinity( scip ) : con->get_rhs();

  // name the row after the pointer of the originating FRowConstraint so
  // every row in the SCIP problem can be uniquely identified for log
  // / debug purposes
  char name[ 32 ];
  std::snprintf( name , sizeof( name ) , "%p" , ( const void * ) con );

  SCIP_CONS * scip_con = nullptr;
  if( qval.empty() )
   SCIP_CALL_ABORT( SCIPcreateConsBasicLinear( scip , & scip_con , name ,
                                               int( rvar.size() ) ,
                                               rvar.data() , rval.data() ,
                                               con_lhs , con_rhs ) );
  else {
   #if SCIP_VERSION < 800
    SCIP_CALL_ABORT( SCIPcreateConsBasicQuadratic( scip , & scip_con , name ,
                     int( rvar.size() ) , rvar.data() , rval.data() ,
                     int( qval.size() ) , qvar1.data() , qvar2.data() ,
                     qval.data() , con_lhs , con_rhs ) );
   #else
    SCIP_CALL_ABORT( SCIPcreateConsBasicQuadraticNonlinear( scip ,
                     & scip_con , name ,
                     int( rvar.size() ) , rvar.data() , rval.data() ,
                     int( qval.size() ) , qvar1.data() , qvar2.data() ,
                     qval.data() , con_lhs , con_rhs ) );
   #endif
   f_check_convex = true;  // the problem may no longer be convex
   }
  // with the search kept, the row is one that SCIP may delete [see
  // f_reopt_rows]
  if( keeps_search() && qval.empty() ) {
   SCIP_CALL_ABORT( SCIPreleaseCons( scip , & scip_con ) );
   cons.push_back( add_reopt_row( name , std::move( rvar ) ,
                                  std::move( rval ) , con_lhs , con_rhs ,
                                  int( cons.size() ) ) );
   continue;
   }
  SCIP_CALL_ABORT( SCIPaddCons( scip , scip_con ) );
  cons.push_back( scip_con );
  SCIP_CALL_ABORT( SCIPreleaseCons( scip , & scip_con ) );
  }
 }  // end( SCIPMILPSolver::add_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::add_dynamic_variable( const ColVariable * var )
{
 add_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::add_dynamic_variables(
                            const std::vector< const ColVariable * > & cols )
{
 if( cols.empty() )
  return;

 // call the method of MILPSolver to update the dictionaries (only), for
 // all the columns at once
 register_dynamic_variables( cols );

 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 vars.reserve( vars.size() + cols.size() );
 for( auto * var : cols ) {
  auto bd = SCIPMILPSolver::get_problem_bounds( *var );
  fix_bounds( *var , bd );  // a Variable may come already fixed

  // variable type
  SCIP_VARTYPE vartype;
  if( var->is_integer() && ( ! relax_int_vars ) ) {
   if( var->is_unitary() && var->is_positive() )
    vartype = SCIP_VARTYPE_BINARY;
   else
    vartype = SCIP_VARTYPE_INTEGER;
   }
  else
   vartype = SCIP_VARTYPE_CONTINUOUS;

  SCIP_VAR * scip_var = nullptr;
  SCIP_CALL_ABORT( SCIPcreateVarBasic( scip , & scip_var , nullptr ,
                                       bd[ 0 ] , bd[ 1 ] , 0.0 , vartype ) );
  vars.push_back( scip_var );
  SCIP_CALL_ABORT( SCIPaddVar( scip , scip_var ) );
  SCIP_CALL_ABORT( SCIPreleaseVar( scip , & scip_var ) );
  }
 }  // end( SCIPMILPSolver::add_dynamic_variables )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::add_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::add_dynamic_bound( con );

 auto var = static_cast< ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )
  throw( std::logic_error(
             "SCIPMILPSolver::add_dynamic_bound: "
             "added a bound on no Variable" ) );

 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )
  throw( std::logic_error(
             "SCIPMILPSolver::add_dynamic_bound: "
             "added a bound on unknown Variable"
			   ) );

 auto bd = SCIPMILPSolver::get_problem_bounds( *var );
 if( keeps_search() ) {  // a row [see the class]
  restrict_column( idx , bd[ 0 ] , bd[ 1 ] );
  return;
  }

 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 SCIP_VAR * scip_var = vars[ idx ];
 SCIP_CALL_ABORT( SCIPchgVarLb( scip , scip_var , bd[ 0 ] ) );
 SCIP_CALL_ABORT( SCIPchgVarUb( scip , scip_var , bd[ 1 ] ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::remove_dynamic_constraint( const FRowConstraint * con )
{
 remove_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::remove_dynamic_constraints(
                         const std::vector< const FRowConstraint * > & rows )
{
 if( rows.empty() )
  return;

 // the indices of the rows, before the removal, all found first
 std::vector< int > del;
 del.reserve( rows.size() );
 for( auto * con : rows ) {
  const int index = index_of_dynamic_constraint( con );
  if( index == Inf< int >() )
   throw( std::runtime_error(
              "SCIPMILPSolver::remove_dynamic_constraints: "
              "dynamic constraint not found" ) );
  del.push_back( index );
  }
 std::sort( del.begin() , del.end() );
 del.erase( std::unique( del.begin() , del.end() ) , del.end() );

 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 // SCIP deletes one constraint at a time, cons is compacted once; once a
 // quadratic row is gone the problem may be convex [see
 // set_assume_convex()]
 for( auto i : del ) {
  if( ! is_linear_cons( i ) )
   f_check_convex = true;
  SCIP_CALL_ABORT( SCIPdelCons( scip , cons[ i ] ) );
  }
 erase_sorted( cons , del );

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_constraints( rows );

 }  // end( SCIPMILPSolver::remove_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::remove_dynamic_variable( const ColVariable * var )
{
 remove_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::remove_dynamic_variables(
                            const std::vector< const ColVariable * > & cols )
{
 if( cols.empty() )
  return;

 // the indices of the columns, before the removal, all found first
 std::vector< int > del;
 del.reserve( cols.size() );
 for( auto * var : cols ) {
  const int index = index_of_dynamic_variable( var );
  if( index == Inf< int >() )
   throw( std::runtime_error(
              "SCIPMILPSolver::remove_dynamic_variables: "
              "dynamic variable not found" ) );
  del.push_back( index );
  }
 std::sort( del.begin() , del.end() );
 del.erase( std::unique( del.begin() , del.end() ) , del.end() );

 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 // the constraints made for the objective may have the variables
 drop_qobj_cons();
 if( obj_aux_con )
  f_check_convex = true;

 // SCIP deletes one variable at a time, vars is compacted once
 std::unordered_set< SCIP_VAR * > gone;
 for( auto j : del ) {
  gone.insert( vars[ j ] );
  SCIP_Bool deleted = FALSE;
  SCIP_CALL_ABORT( SCIPdelVar( scip , vars[ j ] , & deleted ) );
  assert( deleted );
  }
 erase_sorted( vars , del );

 // a term of a deleted column stays in the sum of obj_aux_con, which keeps
 // the variable captured, but it is no longer looked for [see qobj_pos]
 if( ! qobj_pos.empty() )
  std::erase_if( qobj_pos , [ & gone ]( const auto & e ) {
   return( gone.count( e.first.first ) || gone.count( e.first.second ) );
   } );

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_variables( cols );

 }  // end( SCIPMILPSolver::remove_dynamic_variables )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::remove_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::remove_dynamic_bound( con );

 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 // note: this only works because remove_dynamic_constraint[ s ]() do *not*
 //       clear the removed OneVarConstraint, and therefore we can easily
 //       reconstruct which ColVariable it was about
 auto var = static_cast< ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 int idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the ColVariable has been removed
  return;                   // is strange, but there is nothing to do

 SCIP_VAR * scip_var = vars[ idx ];

 auto bd = SCIPMILPSolver::get_problem_bounds( *var );
 SCIP_CALL_ABORT( SCIPchgVarLb( scip , scip_var , bd[ 0 ] ) );
 SCIP_CALL_ABORT( SCIPchgVarUb( scip , scip_var , bd[ 1 ] ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::add_mip_starts( 
  std::vector< std::vector<int> > varidxs, 
  std::vector< std::vector<double> > varvalues )
{
 // SCIP stores no solution with intComputeDuals [see set_par()]
 int maxorigsol = 0;
 SCIP_CALL_ABORT( SCIPgetIntParam( scip , "limits/maxorigsol" ,
                                   & maxorigsol ) );
 if( ( maxorigsol == 0 ) && ( ! varidxs.empty() ) )
  throw( std::runtime_error( "SCIPMILPSolver::add_mip_starts: SCIP stores "
                             "no MIP start with intComputeDuals" ) );

 // with reoptimization SCIP takes a full start only once the problem is
 // transformed, and a partial one only on a new problem: they wait for the
 // solve [see add_pending_starts()]
 if( f_reopt_on ) {
  for( std::size_t i = 0 ; i < varidxs.size() ; ++i ) {
   std::vector< int > given( varidxs[ i ] );
   std::sort( given.begin() , given.end() );
   given.erase( std::unique( given.begin() , given.end() ) , given.end() );
   if( ( int( given.size() ) != numcols ) && keeps_search() )
    f_reset = true;
   f_start_idx.push_back( std::move( varidxs[ i ] ) );
   f_start_val.push_back( std::move( varvalues[ i ] ) );
   }
  return;
  }

 // SCIP takes a solution of the original problem only before it is
 // transformed, e.g., not after a solve
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );

 // Get number of starts
 int nstarts = varidxs.size();

 // Loop over each MIP start
 for( int i = 0; i < nstarts; ++i ) {
  // a start that gives every column is a solution, which SCIP checks
  // before the search; a partial one is completed by a heuristic of SCIP
  std::vector< int > given( varidxs[ i ] );
  std::sort( given.begin() , given.end() );
  given.erase( std::unique( given.begin() , given.end() ) , given.end() );
  SCIP_SOL* newsol;
  if( int( given.size() ) == numcols )
   SCIP_CALL_ABORT( SCIPcreateOrigSol( scip , &newsol , nullptr ) );
  else
   SCIP_CALL_ABORT( SCIPcreatePartialSol( scip , &newsol , nullptr ) );

  // Loop over each provided value
  for( int j = 0; j < varidxs[ i ].size(); ++j ) {
    // Set the value in the partial solution
    int idx = varidxs[ i ][ j ];
    SCIP_CALL_ABORT( SCIPsetSolVal( scip ,	newsol , vars[ idx ] , 
        varvalues[ i ][ j ] ) );	
   }
  // Add the new (partial) solution to the problem
  SCIP_Bool stored;
  SCIP_CALL_ABORT( SCIPaddSolFree( scip , &newsol , &stored ) );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::perform_separation( Configuration * cfg ,
					std::vector< int > & rmatbeg ,
					std::vector< int > & rmatind ,
					std::vector< double > & rmatval ,
					std::vector< double > & rhs ,
               std::vector< double > & lhs )
{
 // note: we assume the Block to have been lock()-ed already and the solution
 //       (be it from the relaxation or feasible) to have been written in the
 //       Variable of the Block
 //
 // since the Block is lock()-ed we assume that we can freely work with the
 // Modification list as no-one has a reason to change it

 // the rows to give: those just separated and those of the pool
 std::vector< const FRowConstraint * > rows;
 separate_in_callback( cfg , rows );

 if( rows.empty() )        // nothing to give
  return;

 rmatbeg.push_back( 0 );   // first element of rmatbeg is fixed

 // add all the rows to the matrix, one by one
 for( auto con : rows ) {
  if( auto f = con->get_function() ) {
   auto * lf = memo_cast< const LinearFunction * >( f );
   if( ! lf )
    throw( std::invalid_argument(
               "SCIPMILPSolver: the Constraint is not linear" ) );

   auto nzcnt = lf->get_num_active_var();
   auto sz = rmatind.size();
   rmatind.resize( sz + nzcnt );
   rmatval.resize( sz + nzcnt );

   // get the coefficients to fill the matrix
   auto iit = rmatind.begin() + sz;
   auto vit = rmatval.begin() + sz;
   for( auto & el : lf->get_v_var() ) {
    *(iit++) = index_of_variable( el.first );
    *(vit++) = el.second * constraints_weight( el.first , con );
    }

   // get the bounds
   auto con_lhs = con->get_lhs();
   auto con_rhs = con->get_rhs();

   rhs.push_back( con_rhs );
   lhs.push_back( con_lhs );

   rmatbeg.push_back( rmatind.size() );
   }
  }  // end( for each row )

 }  // end( SCIPMILPSolver::perform_separation )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_f_cb_mutex( ) {
 
 // we should be in critical section where different SCIP threads may compete
 // for access to the Block: ensure mutual exclusion
 f_callback_mutex.lock();

 // ensure no interference from other threads (except SCIP ones) by also
 // lock()-ing the Block, unless it is owned already; whether it has been is
 // recorded, since unset_f_cb_mutex() cannot tell it from the Block, and
 // if it cannot be the mutex is given back before the exception leaves
 f_cb_block_locked = false;
 if( ! f_Block->is_owned_by( f_id ) ) {
  if( ! f_Block->lock( f_id ) ) {
   f_callback_mutex.unlock();
   throw( std::runtime_error(
              "SCIPMILPSolver: unable to lock the Block" ) );
   }
  f_cb_block_locked = true;
  }
}

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::keep_cb_exception( void ) noexcept
{
 if( ! f_cb_failed.exchange( true , std::memory_order_acq_rel ) )
  f_cb_exception = std::current_exception();
 SCIPinterruptSolve( scip );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::unset_f_cb_mutex( ) {
 
 if( f_cb_block_locked ) {  // unlock the Block, if set_f_cb_mutex() did
  f_cb_block_locked = false;
  f_Block->unlock( f_id );
  }

 // critical section ends here, release the mutex
 f_callback_mutex.unlock();
}

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_par( idx_type par, int value )
{
 // intCutSepPar is now handled by MILPSolver base (the CutSepPar member
 // is inherited, and the base read_lock/write lock policy in compute()
 // uses it to decide the Block locking).

 // mirror intLogVerb into MILPSolver::log_verbosity (for the LP cut
 // separation loop logging) before letting SCIP consume it through the
 // mapping below
 if( par == intLogVerb )
  log_verbosity = value;

 // reoptimization/enable is intReoptimize; this and the parameters that
 // say whether the problem is one that reoptimization is meant for
 // enable or disable it [see sync_reopt()]
 if( ( par >= intFirstSCIPPar ) && ( par < intLastAlgParSCPS ) &&
     ( SMSpp_to_SCIP_int_pars[ par - intFirstSCIPPar ] ==
       "reoptimization/enable" ) )
  par = intReoptimize;
 if( ( par == intReoptimize ) || ( par == intCutSepPar ) ||
     ( par == intRelaxIntVars ) ) {
  MILPRelaxationSolver::set_par( par , value );
  sync_reopt();
  return;
  }

 // Solver parameters explicitly mapped in SCIP
 switch( par ) {
  case( intComputeDuals ):
   if( ( value != 0 ) == ( ComputeDuals != 0 ) ) {
    ComputeDuals = value;
    return;
    }
   ComputeDuals = value;
   if( ! value ) {  // the settings switched off below are given back
    SCIP_CALL_ABORT( SCIPsetPresolving( scip , SCIP_PARAMSETTING_DEFAULT ,
					TRUE ) );
    SCIP_CALL_ABORT( SCIPsetHeuristics( scip , SCIP_PARAMSETTING_DEFAULT ,
					TRUE ) );
    for( auto name : { "propagating/maxroundsroot" , "propagating/maxrounds" ,
		       "misc/allowstrongdualreds" , "misc/allowweakdualreds" ,
		       "limits/maxorigsol" } )
     SCIP_CALL_ABORT( SCIPresetParam( scip , name ) );
    return;
    }
   // Disable all the algorithms that run before the call to the Solver.
   SCIP_CALL_ABORT( SCIPsetPresolving(scip, SCIP_PARAMSETTING_OFF, TRUE) );
   SCIP_CALL_ABORT( SCIPsetIntParam(scip, "propagating/maxroundsroot", 0) );
   SCIP_CALL_ABORT( SCIPsetIntParam(scip, "propagating/maxrounds", 0) );
   SCIP_CALL_ABORT( SCIPsetHeuristics(scip, SCIP_PARAMSETTING_OFF, TRUE) );
   // and the dual reductions, which keep a primal optimum but are free to
   // destroy the dual one: with them on the values below are those of a
   // problem that is not the one whose duals were asked for
   SCIP_CALL_ABORT( SCIPsetBoolParam(scip, "misc/allowstrongdualreds",
                                     FALSE) );
   SCIP_CALL_ABORT( SCIPsetBoolParam(scip, "misc/allowweakdualreds",
                                     FALSE) );
   // and the solutions of the previous solve, which SCIP keeps when the
   // problem changes and gives the next solve as candidates: one that is
   // still optimal becomes the best solution in place of that of the LP,
   // which is the one the duals belong to
   SCIP_CALL_ABORT( SCIPsetIntParam(scip, "limits/maxorigsol", 0) );

   return;
  case( intMaxIter ):
   SCIP_CALL_ABORT( SCIPsetLongintParam( scip, "limits/nodes", value ) );
   return;
  case( intMaxSol ):
   SCIP_CALL_ABORT( SCIPsetIntParam( scip, "limits/solutions", value ) );
   return;
  case( intLogVerb ):
   SCIP_CALL_ABORT( SCIPsetIntParam( scip, "display/verblevel", value ) );
   return;
  }

 // SCIP parameters
 if( par >= intFirstSCIPPar && par < intLastAlgParSCPS ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_int_pars[ par - intFirstSCIPPar ];

  // Bool, int and long SCIP parameters are handled as SMS++ int parameters
  SCIP_PARAM * param = SCIPgetParam( scip , scip_par.c_str() );
  SCIP_PARAMTYPE type = SCIPparamGetType( param );

  if( type == SCIP_PARAMTYPE_BOOL )
   SCIP_CALL_ABORT( SCIPsetBoolParam( scip , scip_par.c_str() , value ) );
  else
   if( type == SCIP_PARAMTYPE_INT )
    SCIP_CALL_ABORT( SCIPsetIntParam( scip , scip_par.c_str() , value ) );
   else
    if( type == SCIP_PARAMTYPE_LONGINT )
     SCIP_CALL_ABORT( SCIPsetLongintParam( scip , scip_par.c_str() , value ) );

  return;
  }

 MILPRelaxationSolver::set_par( par, value );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_par( idx_type par , double value )
{
 // Solver parameters explicitly mapped in SCIP
 switch( par ) {
  case( dblMaxTime ): {
   // a time limit out of the range of the parameter (an infinite or a
   // negative one) is taken as the nearest end of the range, which SCIP
   // would refuse, aborting
   auto p = SCIPgetParam( scip , "limits/time" );
   SCIP_CALL_ABORT( SCIPsetRealParam( scip , "limits/time" ,
                     std::clamp( value , SCIPparamGetRealMin( p ) ,
                                 SCIPparamGetRealMax( p ) ) ) );
   return;
   }
  case( dblRelAcc ):  // the gaps of Solver are the stopping gaps of SCIP
  case( dblAbsAcc ):
  case( dblFAccSol ): {
   // a value out of the range of the parameter (an infinite gap, say) is
   // taken as the nearest end of the range, which SCIP would refuse
   const char * name = par == dblRelAcc ? "limits/gap" :
                       par == dblAbsAcc ? "limits/absgap" :
                                          "numerics/feastol";
   auto p = SCIPgetParam( scip , name );
   SCIP_CALL_ABORT( SCIPsetRealParam( scip , name ,
                     std::clamp( value , SCIPparamGetRealMin( p ) ,
                                 SCIPparamGetRealMax( p ) ) ) );
   return;
   }
  case( dblUpCutOff ): UpCutOff = value; return;
  case( dblLwCutOff ): LwCutOff = value; return;
  case( dblRAccSol ):  // SCIP keeps no pool of solutions by their gap
  case( dblAAccSol ): return;
  }

 // SCIP parameters
 if( par >= dblFirstSCIPPar && par < dblLastAlgParSCPS ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_dbl_pars[ par - dblFirstSCIPPar ];
  SCIP_CALL_ABORT( SCIPsetRealParam( scip , scip_par.c_str() , value ) );
  return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_par( idx_type par , std::string && value )
{
 // set the solver log to a specific file
 if( par == strLogFileName ) {
  SCIPsetMessagehdlrLogfile( scip , value.c_str() );
  return;
 }

 // SCIP parameters
 if( par >= strFirstSCIPPar && par < strLastAlgParSCPS ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_str_pars[ par - strFirstSCIPPar ];

  // char and string SCIP parameters are handled as SMS++ string parameters
  SCIP_PARAM * param = SCIPgetParam( scip , scip_par.c_str() );
  SCIP_PARAMTYPE type = SCIPparamGetType( param );

  if( type == SCIP_PARAMTYPE_CHAR )
   SCIP_CALL_ABORT( SCIPsetCharParam( scip , scip_par.c_str() ,
				      value[ 0 ] ) );
  else
   if( type == SCIP_PARAMTYPE_STRING )
    SCIP_CALL_ABORT( SCIPsetStringParam( scip , scip_par.c_str() ,
					 value.c_str() ) );
  return;
  }

 MILPRelaxationSolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_par( idx_type par , std::vector< int > && value )
{
 if( par == vintCutSepCfgInd ) {
  CutSepCfgInd = std::move( value );
  return;
  }

 // MILPSolver and its ancestors have no set_par( std::vector< int > ),
 // so avoid calling it
 // MILPSolver::set_par( par, std::move( value ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void SCIPMILPSolver::set_par( idx_type par ,
			     std::vector< std::string > && value )
{
 if( par == vstrConfigDBFName ) {
  auto sz = value.size();
  // delete existing Configuration with index larger than the new size
  for( Index i = sz ; i < v_ConfigDB.size() ; ++i )
   delete v_ConfigDB[ i ];
  // resize the Configuration DB: if the new size is larger than the
  // old ones, the new Configuration defaut to nullptr
  v_ConfigDB.resize( sz , nullptr );
  // resize the configuration names: this makes the next step easier, as
  // any non-existing element will be an empty string and therefore not
  // equal to en existing one unless the existing is empty as well, but
  // this implies that the Configuration is nullptr so it works
  ConfigDBFName.resize( sz );
  // for each new configuration check if the filename is the same as
  // the existing one: if so leave the existing one, otherwise
  // substitute it with a newly loaded one
  for( Index i = 0 ; i < sz ; ++i )
   if( ConfigDBFName[ i ] != value[ i ] ) {
    delete v_ConfigDB[ i ];
    v_ConfigDB[ i ] = Configuration::deserialize( value[ i ] );
    }
  // finally store the new names in place of the existing ones
  ConfigDBFName = std::move( value );
  return;
  }

 // MILPSolver and its ancestors have no
 // set_par( std::vector< std::string > ), so avoid calling it
 // MILPSolver::set_par( par, std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

ThinComputeInterface::idx_type SCIPMILPSolver::get_num_int_par( void ) const
{
 return( MILPRelaxationSolver::get_num_int_par() + intLastAlgParSCPS
	                               - intLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type SCIPMILPSolver::get_num_str_par( void ) const
{
 return( MILPRelaxationSolver::get_num_str_par() + strLastAlgParSCPS
	                               - strLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type SCIPMILPSolver::get_num_dbl_par( void ) const
{
 return( MILPRelaxationSolver::get_num_dbl_par() + dblLastAlgParSCPS
	                               - dblLastAlgParMRS );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type SCIPMILPSolver::get_num_vint_par( void ) const {
 return( MILPSolver::get_num_vint_par()
	 + vintLastAlgParCPXS - vintLastAlgParMILP );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type SCIPMILPSolver::get_num_vstr_par( void ) const {
 return( MILPSolver::get_num_vstr_par()
	 + vstrLastAlgParCPXS - vstrLastAlgParMILP );
 }

/*--------------------------------------------------------------------------*/

int SCIPMILPSolver::get_int_par( idx_type par ) const
{
 int value;
 SCIP_Bool bool_val;
 SCIP_Longint long_val;

 // solver parameters explicitly mapped in SCIP
 // (intCutSepPar is now handled by MILPSolver base)
 switch( par ) {
  case( intComputeDuals ):
   return( ComputeDuals );
  case( intMaxIter ):
   SCIP_CALL_ABORT( SCIPgetLongintParam( scip , "limits/nodes" , & long_val
					 ) );
   return( ( int ) long_val );
  case( intMaxSol ):
   SCIP_CALL_ABORT( SCIPgetIntParam( scip , "limits/solutions" , & value ) );
   return( value );
  case( intLogVerb ):
   SCIP_CALL_ABORT( SCIPgetIntParam( scip , "display/verblevel" , & value ) );
   return( value );
  }

 // SCIP parameters
 if( ( par >= intFirstSCIPPar ) && ( par < intLastAlgParSCPS ) ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_int_pars[ par - intFirstSCIPPar ];

  // reoptimization/enable is intReoptimize [see the class]
  if( scip_par == "reoptimization/enable" )
   return( reoptimize );

  // Bool, int and long SCIP parameters are handled as SMS++ int parameters
  SCIP_PARAM * param = SCIPgetParam( scip , scip_par.c_str() );
  SCIP_PARAMTYPE type = SCIPparamGetType( param );

  switch( type ) {
   case( SCIP_PARAMTYPE_BOOL ):
    SCIP_CALL_ABORT( SCIPgetBoolParam( scip , scip_par.c_str() , & bool_val
				       ) );
    return( ( int ) bool_val );
   case( SCIP_PARAMTYPE_INT ):
    SCIP_CALL_ABORT( SCIPgetIntParam( scip , scip_par.c_str() , & value ) );
    return( value );
   case( SCIP_PARAMTYPE_LONGINT ):
    SCIP_CALL_ABORT( SCIPgetLongintParam( scip , scip_par.c_str() ,
					  & long_val ) );
    return( ( int ) long_val );
   default:;  // here just to avoid a pesky warning
   }
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double SCIPMILPSolver::get_dbl_par( idx_type par ) const
{
 double value;

 // solver parameters explicitly mapped in SCIP
 switch( par ) {
  case( dblMaxTime ):
   SCIP_CALL_ABORT( SCIPgetRealParam( scip , "limits/time" , & value ) );
   return( value );
  case( dblRelAcc ):
   SCIP_CALL_ABORT( SCIPgetRealParam( scip , "limits/gap" , & value ) );
   return( value );
  case( dblAbsAcc ):
   SCIP_CALL_ABORT( SCIPgetRealParam( scip , "limits/absgap" , & value ) );
   return( value );
  case( dblUpCutOff ): return( UpCutOff );
  case( dblLwCutOff ): return( LwCutOff );
  case( dblRAccSol ):
  case( dblAAccSol ): return( Inf< double >() );
  case( dblFAccSol ):
   SCIP_CALL_ABORT( SCIPgetRealParam( scip , "numerics/feastol" , & value ) );
   return( value );
  }

 // SCIP parameters
 if( ( par >= dblFirstSCIPPar ) && ( par < dblLastAlgParSCPS ) ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_dbl_pars[ par - dblFirstSCIPPar ];
  SCIP_CALL_ABORT( SCIPgetRealParam( scip, scip_par.c_str(), &value ) );
  return( value );
 }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & SCIPMILPSolver::get_str_par( idx_type par ) const
{
 static thread_local std::string value;
 char * str_val;

 // SCIP parameters
 if( ( par >= strFirstSCIPPar ) && ( par < strLastAlgParSCPS ) ) {
  const auto & scip_par = SMSpp_to_SCIP_str_pars[ par - strFirstSCIPPar ];

  // char and string SCIP parameters are handled as SMS++ string parameters
  SCIP_PARAM * param = SCIPgetParam( scip, scip_par.c_str() );
  SCIP_PARAMTYPE type = SCIPparamGetType( param );

  switch( type ) {
   case( SCIP_PARAMTYPE_CHAR ):
    value.resize( 1 );
    SCIP_CALL_ABORT( SCIPgetCharParam( scip , scip_par.c_str() ,
				       value.data() ) );
    return( value );
   case( SCIP_PARAMTYPE_STRING ):
    SCIP_CALL_ABORT( SCIPgetStringParam( scip , scip_par.c_str() ,
					 & str_val ) );
    value = str_val;
    return( value );
   default:;  // here just to avoid a pesky warning
   }
  }

 return( MILPRelaxationSolver::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< int > & SCIPMILPSolver::get_vint_par( idx_type par ) const
{
 if( par == vintCutSepCfgInd )
  return( CutSepCfgInd );

 return( MILPSolver::get_vint_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< std::string > & SCIPMILPSolver::get_vstr_par( idx_type par )
 const
{
 if( par == vstrConfigDBFName )
  return( ConfigDBFName );

 return( MILPSolver::get_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int SCIPMILPSolver::get_dflt_int_par( idx_type par ) const
{
 // intCutSepPar is now handled by MILPSolver base
 if( par == intComputeDuals )
  return( 0 );

 int value;
 SCIP_Longint long_val;
 SCIP_PARAM * param;

 // Solver parameters explicitly mapped in SCIP
 switch( par ) {
  case( intMaxIter ):
   param = SCIPgetParam( scip , "limits/nodes" );
   return( ( int ) SCIPparamGetLongintDefault( param ) );
  case( intMaxSol ):
   param = SCIPgetParam( scip , "limits/solutions" );
   return( SCIPparamGetIntDefault( param ) );
  case( intLogVerb ):
   param = SCIPgetParam( scip, "display/verblevel" );
   return( SCIPparamGetIntDefault( param ) );
  }

 // SCIP parameters
 if( ( par >= intFirstSCIPPar ) && ( par < intLastAlgParSCPS ) ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_int_pars[ par - intFirstSCIPPar ];

  // the store of finite solutions is on by default [see SCIPMILPSolver()],
  // and so is reoptimization, which is intReoptimize [see the class]
  if( ( scip_par == "misc/finitesolutionstore" ) ||
      ( scip_par == "reoptimization/enable" ) )
   return( 1 );

  // Bool, int and long SCIP parameters are handled as SMS++ int parameters
  param = SCIPgetParam( scip , scip_par.c_str() );

  switch( SCIPparamGetType( param ) ) {
   case( SCIP_PARAMTYPE_BOOL ):
    return( ( int ) SCIPparamGetBoolDefault( param ) );
   case( SCIP_PARAMTYPE_INT ):
    return( SCIPparamGetIntDefault( param ) );
   case( SCIP_PARAMTYPE_LONGINT ):
    return( ( int ) SCIPparamGetLongintDefault( param ) );
   default:;  // here just to avoid a pesky warning
   }
  }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double SCIPMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 double value;
 SCIP_PARAM * param;

 switch( par ) {
  case( dblMaxTime ):
   param = SCIPgetParam( scip , "limits/time" );
   return( SCIPparamGetRealDefault( param ) );
  case( dblRelAcc ):
   param = SCIPgetParam( scip , "limits/gap" );
   return( SCIPparamGetRealDefault( param ) );
  case( dblAbsAcc ):
   param = SCIPgetParam( scip , "limits/absgap" );
   return( SCIPparamGetRealDefault( param ) );
  case( dblUpCutOff ): return( Inf< double >() );
  case( dblLwCutOff ): return( -Inf< double >() );
  case( dblRAccSol ):
  case( dblAAccSol ): return( Inf< double >() );
  case( dblFAccSol ):
   param = SCIPgetParam( scip , "numerics/feastol" );
   return( SCIPparamGetRealDefault( param ) );
  }

 // SCIP parameters
 if( ( par >= dblFirstSCIPPar ) && ( par < dblLastAlgParSCPS ) ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_dbl_pars[ par - dblFirstSCIPPar ];

  param = SCIPgetParam( scip , scip_par.c_str() );
  //?? SCIP_PARAMTYPE type = SCIPparamGetType( param );
  return( SCIPparamGetRealDefault( param ) );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & SCIPMILPSolver::get_dflt_str_par( idx_type par ) const
{
 static thread_local std::string value;
 char * str_val;

 // SCIP parameters
 if( ( par >= strFirstSCIPPar ) && ( par < strLastAlgParSCPS ) ) {
  const std::string & scip_par =
   SMSpp_to_SCIP_str_pars[ par - strFirstSCIPPar ];

  // char and string SCIP parameters are handled as SMS++ string parameters
  SCIP_PARAM * param = SCIPgetParam( scip , scip_par.c_str() );

  switch( SCIPparamGetType( param ) ) {
   case( SCIP_PARAMTYPE_CHAR ):
    value.resize( 1 );
    value[ 0 ] = SCIPparamGetCharDefault( param );
    return( value );
   case( SCIP_PARAMTYPE_STRING ):
    str_val = SCIPparamGetStringDefault( param );
    value = str_val;
    return( value );
   default:;  // here just to avoid a pesky warning
   }
  }

 return( MILPRelaxationSolver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< int > & SCIPMILPSolver::get_dflt_vint_par( idx_type par )
 const
{
 static std::vector< int > _empty;
 if( par == vintCutSepCfgInd )
  return( _empty );

 return( MILPSolver::get_dflt_vint_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< std::string > & SCIPMILPSolver::get_dflt_vstr_par(
							idx_type par ) const
{
 static std::vector< std::string > _empty;
 if( par == vstrConfigDBFName )
  return( _empty );

 return( MILPSolver::get_dflt_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type SCIPMILPSolver::int_par_str2idx( const std::string & name )
 const
{
 // intCutSepPar is now handled by MILPSolver::int_par_str2idx()

 if( name == "intComputeDuals" )
  return( intComputeDuals );

 // SCIP parameters
 auto it = find_if( SCIP_to_SMSpp_int_pars.begin(),
                    SCIP_to_SMSpp_int_pars.end(),
                    [ & ]( const auto & pair ) {
                     return( pair.first == name );
                     } );

 if( ( it != SCIP_to_SMSpp_int_pars.end() ) && ( it->first == name ) )
  return( it->second );

 return( MILPRelaxationSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & SCIPMILPSolver::int_par_idx2str( idx_type idx ) const
{
 // intCutSepPar is now handled by MILPSolver::int_par_idx2str() (via the
 // fall-through at the end of this method)

 static const std::string _intComputeDuals = "intComputeDuals";
 if( idx == intComputeDuals)
  return( _intComputeDuals );

 // SCIP parameters
 if( ( idx >= intFirstSCIPPar ) && ( idx < intLastAlgParSCPS ) )
  return( SMSpp_to_SCIP_int_pars[ idx - intFirstSCIPPar ] );


 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type SCIPMILPSolver::dbl_par_str2idx( const std::string & name )
 const
{
 // SCIP parameters
 auto it = find_if( SCIP_to_SMSpp_dbl_pars.begin() ,
                    SCIP_to_SMSpp_dbl_pars.end() ,
                    [ & ]( const auto & pair ) {
                     return( pair.first == name );
                     } );

 if( ( it != SCIP_to_SMSpp_dbl_pars.end() ) && ( it->first == name ) )
  return( it->second );

 return( MILPRelaxationSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & SCIPMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 // SCIP parameters
 if( ( idx >= dblFirstSCIPPar ) && ( idx < dblLastAlgParSCPS ) )
  return( SMSpp_to_SCIP_dbl_pars[ idx - dblFirstSCIPPar ] );

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type SCIPMILPSolver::str_par_str2idx( const std::string & name )
 const
{
 // SCIP parameters
 auto it = find_if( SCIP_to_SMSpp_str_pars.begin() ,
                    SCIP_to_SMSpp_str_pars.end() ,
                    [ & ]( const auto & pair ) {
		     return( pair.first == name );
                     } );

 if( ( it != SCIP_to_SMSpp_str_pars.end() ) && ( it->first == name ) )
  return( it->second );

 return( MILPRelaxationSolver::str_par_str2idx( name ) );
}

/*--------------------------------------------------------------------------*/

const std::string & SCIPMILPSolver::str_par_idx2str( idx_type idx ) const
{
 // SCIP parameters
 if( ( idx >= strFirstSCIPPar ) && ( idx < strLastAlgParSCPS ) )
  return( SMSpp_to_SCIP_str_pars[ idx - strFirstSCIPPar ] );

 return( MILPRelaxationSolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type SCIPMILPSolver::vint_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vintCutSepCfgInd" )
  return( vintCutSepCfgInd );

 return( MILPSolver::vint_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & SCIPMILPSolver::vint_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vintCutSepCfgInd";
 if( idx == vintCutSepCfgInd )
  return( _pars );

 return( MILPSolver::vint_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type SCIPMILPSolver::vstr_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vstrConfigDBFName" )
  return( vstrConfigDBFName );

 return( MILPSolver::vstr_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & SCIPMILPSolver::vstr_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vstrConfigDBFName";
 if( idx == vstrConfigDBFName )
  return( _pars );

 return( MILPSolver::vstr_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

#ifdef MILPSolver_DEBUG

bool NotIsNull( SCIP_VAR * v ) { return( ! ( v == NULL) ); }

void SCIPMILPSolver::check_status( void )
{
 int n_aux_var = ( obj_aux_var != nullptr ) ? 1 : 0;
 auto tmp = SCIPgetNVars( scip ) - n_aux_var;
 if( numcols != tmp )
  DEBUG_LOG( "numcols is " << numcols << " but SCIPgetNVars() returns "
	     << tmp << std::endl );

 tmp = SCIPgetNConss( scip ) - n_aux_var;
 if( numrows != tmp )
  DEBUG_LOG( "numrows is " << numrows << " but SCIPgetNConss() returns "
	     << tmp << std::endl );

 tmp = SCIPgetNBinVars( scip ) + SCIPgetNIntVars( scip );
 if( int_vars != tmp )
  DEBUG_LOG( "int_vars is " << int_vars << " but SCIP has actually "
	     << tmp << " integer variables" << std::endl );

 MILPSolver::check_status();
 }

#endif

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE METHODS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

Configuration * SCIPMILPSolver::get_cfg( Index ci ) const
{
 if( ci >= CutSepCfgInd.size() )
  return( nullptr );
 auto dbi = CutSepCfgInd[ ci ];
 if( ( dbi < 0 ) || ( Index( dbi ) >= v_ConfigDB.size() ) )
  return( nullptr );
 return( v_ConfigDB[ dbi ] );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::generate_qcon_matrix( std::vector< SCIP_VAR * > & qidx1 ,
			  std::vector< SCIP_VAR * > & qidx2 ,
			  std::vector< double > & qcoeff ,
        Index row )
{
  auto qmat = q_part[ row ];

  qidx1.resize( qmat.size() );
  qidx2.resize( qmat.size() );
  qcoeff.resize( qmat.size() );
  int k_term = 0;
  for ( auto entry : qmat ) {
    auto idx = entry.first; // couple of indices
    int idx1 = idx.first;
    int idx2 = idx.second;
    qidx1[ k_term ] = vars[ idx1 ];
    qidx2[ k_term ] = vars[ idx2 ];
    qcoeff[ k_term ] = entry.second;
    ++k_term;
  }
}

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::generate_qcon_lincoeff( std::vector< SCIP_VAR * > & lidx ,
			  std::vector< double > & lcoeff ,
        Index row )
{
  int nzcnt = matcnt[ row ];
  int start = matbeg[ row ];

  lidx.reserve( nzcnt );
  lcoeff.reserve( nzcnt );

  // get the coefficients to fill the matrix
  for( int j = 0 ; j < nzcnt ; j++ ) {
    int idx = matind[ start + j ];
    lidx.push_back( vars[ idx ] );
    lcoeff.push_back( matval[ start + j ] );
  }
}

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::generate_qobj_matrix( std::vector< SCIP_VAR * > & qidx1 ,
			  std::vector< SCIP_VAR * > & qidx2 ,
			  std::vector< double > & qcoeff )
{
 // the terms are the children of the sum of obj_aux_con in this order,
 // the auxiliary variable coming last [see qobj_pos]

 // Add diagonal terms
 for( int i = 0 ; i < numcols ; i++ )
  if( q_objective[ i ] != 0 ) {
   qobj_pos.try_emplace( std::make_pair( vars[ i ] , vars[ i ] ) ,
                         int( qidx1.size() ) );
   qidx1.push_back( vars[ i ] );
   qidx2.push_back( vars[ i ] );
   qcoeff.push_back( - q_objective[ i ] );
   }

 // Now copy all the off-diagonal terms
 for( std::size_t j = 0 ; j < ndq_objective.size() ; j++ ) {
  auto v1 = vars[ ndq_rowind[ j ] ];
  auto v2 = vars[ ndq_colind[ j ] ];
  qobj_pos.try_emplace( std::make_pair( v1 , v2 ) , int( qidx1.size() ) );
  qidx1.push_back( v1 );
  qidx2.push_back( v2 );
  qcoeff.push_back( - ndq_objective[ j ] );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::create_new_qobj( std::vector< SCIP_VAR * > & qidx1 ,
                                      std::vector< SCIP_VAR * > & qidx2 ,
                                      std::vector< double > & qcoeff ) {
 /* Nonlinear objective functions are not supported by SCIP and must be 
  *  modeled as constraint function. Thus, a problem like min xQx is
  *  reformulated into min z  s.t. z >= xQx. */

 // the terms are the children of the sum of obj_aux_con in this order,
 // the auxiliary variable coming last [see qobj_pos]
 qobj_pos.clear();
 for( std::size_t i = 0 ; i < qidx1.size() ; ++i )
  qobj_pos.try_emplace( std::make_pair( qidx1[ i ] , qidx2[ i ] ) , int( i ) );

  // Add auxiliary variable
  SCIP_Real z_lb = - SCIPinfinity( scip );
  SCIP_Real z_ub = SCIPinfinity( scip ) ;

  SCIP_VARTYPE z_type = SCIP_VARTYPE_CONTINUOUS;

  SCIP_VAR * z = nullptr;
  SCIP_CALL_ABORT( SCIPcreateVarBasic( scip , & z , nullptr , 
                                z_lb  , z_ub , 1 , z_type ) );
  SCIP_CALL_ABORT( SCIPaddVar( scip , z ) );
  obj_aux_var = z;
  SCIP_CALL_ABORT( SCIPreleaseVar( scip , & z ) );

  // Add auxiliary constraints z >= xQx
  SCIP_Real con_lhs;
  SCIP_Real con_rhs;
  if( objsense == 1 ) {
    con_lhs = 0;
    con_rhs = SCIPinfinity( scip );
  }
  else{
    con_rhs = 0;
    con_lhs = -SCIPinfinity( scip );
  }
  SCIP_Real lincoef = 1;

  SCIP_CONS * con = nullptr;
  SCIP_VAR * linvar = obj_aux_var;
  std::string name = "aux_qobj_con";

  #if SCIP_VERSION < 800
    SCIP_CALL_ABORT( SCIPcreateConsBasicQuadratic( scip , & con ,
        name.c_str() , 1 , & linvar , & lincoef , qidx1.size() , qidx1.data() ,
        qidx2.data() , qcoeff.data() , con_lhs , con_rhs ) );
  #else
    SCIP_CALL_ABORT( SCIPcreateConsBasicQuadraticNonlinear( scip , & con ,
        name.c_str() , 1 , & linvar , & lincoef , qidx1.size() , qidx1.data() ,
        qidx2.data() , qcoeff.data() , con_lhs , con_rhs ) );
  #endif

  SCIP_CALL_ABORT( SCIPaddCons( scip , con ) );
  obj_aux_con = con;
  SCIP_CALL_ABORT( SCIPreleaseCons( scip , &con ) );

 // whether the problem is convex is told SCIP before the next solve
 f_check_convex = true;
}

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::chg_qobj_coef( SCIP_VAR * v1 , SCIP_VAR * v2 ,
                                    double c , bool delta )
{
 if( ! obj_aux_con ) {
  if( c != 0 ) {
   std::vector< SCIP_VAR * > q1 = { v1 };
   std::vector< SCIP_VAR * > q2 = { v2 };
   std::vector< double > qc = { c };
   create_new_qobj( q1 , q2 , qc );
   }
  return;
  }

 auto qexpr = SCIPgetExprNonlinear( obj_aux_con );

 if( auto it = qobj_pos.find( std::make_pair( v1 , v2 ) ) ;
     it != qobj_pos.end() ) {
  // the coefficient is written in the sum, where a 0 stays
  auto & coef = SCIPgetCoefsExprSum( qexpr )[ it->second ];
  double nc = delta ? coef + c : c;
  // a sum that brings the coefficient back to 0 up to the rounding is 0: a
  // residue is enough to make a convex objective look not convex
  const double eps = 64 * std::numeric_limits< double >::epsilon();
  if( delta && ( std::abs( nc ) <=
                 eps * std::max( std::abs( coef ) , std::abs( c ) ) ) )
   nc = 0;
  if( nc == coef )
   return;
  coef = nc;
  }
 else {
  if( c == 0 )
   return;

  // the new term, the product or the square of the variables as the
  // others are, which SCIP reads as quadratic, is appended to the sum
  const int pos = SCIPexprGetNChildren( qexpr );
  SCIP_EXPR * term;
  SCIP_EXPR * x[ 2 ];
  SCIP_CALL_ABORT( SCIPcreateExprVar( scip , & x[ 0 ] , v1 , nullptr ,
				      nullptr ) );
  if( v1 == v2 )
   SCIP_CALL_ABORT( SCIPcreateExprPow( scip , & term , x[ 0 ] , 2 ,
				       nullptr , nullptr ) );
  else {
   SCIP_CALL_ABORT( SCIPcreateExprVar( scip , & x[ 1 ] , v2 , nullptr ,
				       nullptr ) );
   SCIP_CALL_ABORT( SCIPcreateExprProduct( scip , & term , 2 , x , 1 ,
					   nullptr , nullptr ) );
   SCIP_CALL_ABORT( SCIPreleaseExpr( scip , & x[ 1 ] ) );
   }
  SCIP_CALL_ABORT( SCIPreleaseExpr( scip , & x[ 0 ] ) );
  SCIP_CALL_ABORT( SCIPaddExprNonlinear( scip , obj_aux_con , term , c ) );
  SCIP_CALL_ABORT( SCIPreleaseExpr( scip , & term ) );
  qobj_pos.emplace( std::make_pair( v1 , v2 ) , pos );
  }

 // the quadratic representation SCIP may have of the sum is out of date
 SCIPfreeExprQuadratic( scip , qexpr );
 f_check_convex = true;

 }  // end( SCIPMILPSolver::chg_qobj_coef )

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_assume_convex( void )
{
 /* SCIP proves a quadratic convex only if it has LAPACK (through Ipopt), and
  * otherwise takes a non-separable one for nonconvex and solves the problem
  * by spatial branch-and-bound, which on unbounded variables need not end.
  * Hence SCIP is told that the problem is convex when it is: when the only
  * nonlinear constraint is the auxiliary one of a quadratic objective whose
  * matrix is positive semidefinite in a minimization (negative in a
  * maximization), as checked here on the expression of obj_aux_con. */
 if( ! SCIPgetParam( scip , "constraints/nonlinear/assumeconvex" ) )
  return;

 // the constraints made for the previous Objective may not be valid for
 // this one
 drop_qobj_cons();

 bool convex = obj_aux_con && ( numquadrows == 0 );

 if( convex ) {
  // the expression is z + sum_k c_k x_i(k) x_j(k), and the set it bounds
  // is convex if sum_k c_k x_i(k) x_j(k) is concave, its lower side being
  // the finite one, or convex, its upper side being
  auto expr = SCIPgetExprNonlinear( obj_aux_con );
  const double sign = SCIPisInfinity( scip ,
				      - SCIPgetLhsNonlinear( obj_aux_con ) )
                      ? 1 : -1;
  // the quadratic representation of the expression is made anew, since
  // the one SCIP keeps may predate the terms added since
  SCIPfreeExprQuadratic( scip , expr );
  SCIP_Bool isquad = FALSE;
  SCIP_CALL_ABORT( SCIPcheckExprQuadratic( scip , expr , & isquad ) );
  int nlin = 0 , nquad = 0 , nbil = 0;
  SCIP_EXPR ** linexprs = nullptr;
  if( isquad )
   SCIPexprGetQuadraticData( expr , nullptr , & nlin , & linexprs , nullptr ,
			     & nquad , & nbil , nullptr , nullptr );
  else
   convex = false;

  // a linear term that is not a variable is a part of the quadratic that
  // SCIP has not recognised
  for( int k = 0 ; k < nlin ; ++k )
   if( ! SCIPisExprVar( scip , linexprs[ k ] ) )
    convex = false;

  // the same variable may be in more than one expression (one for each
  // term it is in, until SCIP simplifies the expression), hence the map
  std::map< SCIP_VAR * , int > pos;
  auto index = [ this , & pos , & convex ]( SCIP_EXPR * e ) {
   if( ! SCIPisExprVar( scip , e ) ) {
    convex = false;
    return( 0 );
    }
   return( pos.try_emplace( SCIPgetVarExprVar( e ) , int( pos.size() ) )
	   .first->second );
   };

  std::vector< std::tuple< int , int , double > > terms;
  for( int k = 0 ; k < nquad ; ++k ) {
   SCIP_EXPR * e;
   SCIP_Real sqrcoef;
   SCIPexprGetQuadraticQuadTerm( expr , k , & e , nullptr , & sqrcoef ,
				 nullptr , nullptr , nullptr );
   if( sqrcoef != 0 ) {
    const int i = index( e );
    terms.emplace_back( i , i , sign * sqrcoef );
    }
   }
  for( int k = 0 ; k < nbil ; ++k ) {
   SCIP_EXPR * e1;
   SCIP_EXPR * e2;
   SCIP_Real coef;
   SCIPexprGetQuadraticBilinTerm( expr , k , & e1 , & e2 , & coef , nullptr ,
				  nullptr );
   const int i = index( e1 );
   const int j = index( e2 );
   terms.emplace_back( i , j , sign * coef / 2 );
   terms.emplace_back( j , i , sign * coef / 2 );
   }

  double maxc = 1;
  for( const auto & t : terms )
   maxc = std::max( maxc , std::abs( std::get< 2 >( t ) ) );
  const double tol = 1e-9 * maxc;

  if( convex && ( nbil == 0 ) ) {
   // a separable one is convex if each of its squares is
   for( const auto & t : terms )
    if( std::get< 2 >( t ) < - tol )
     convex = false;
   }
  else
   if( convex ) {
    // a non-separable one if its matrix Q is positive semidefinite, i.e.,
    // if Q + tol I is positive definite up to the tolerance: by Sylvester's
    // law of inertia, if all the pivots of its sparse LDL^T factorization
    // are positive, which costs far less than the eigenvalues of a dense Q
    // on the matrices of many variables and few terms of a QP
    std::vector< Eigen::Triplet< double > > trip;
    trip.reserve( terms.size() + pos.size() );
    for( const auto & [ i , j , v ] : terms )
     trip.emplace_back( i , j , v );
    for( int i = 0 ; i < int( pos.size() ) ; ++i )
     trip.emplace_back( i , i , tol );

    Eigen::SparseMatrix< double > Q( pos.size() , pos.size() );
    Q.setFromTriplets( trip.begin() , trip.end() );

    Eigen::SimplicialLDLT< Eigen::SparseMatrix< double > > ldlt( Q );
    convex = ( ldlt.info() == Eigen::Success ) &&
             ( ldlt.vectorD().minCoeff() > 0 );
    }

  if( convex )
   make_qobj_cut( terms , pos , nbil == 0 , tol );
  }

 SCIP_CALL_ABORT( SCIPsetBoolParam( scip ,
				    "constraints/nonlinear/assumeconvex" ,
				    convex ? TRUE : FALSE ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::set_aux_con_active( bool active )
{
 const SCIP_Bool a = active ? TRUE : FALSE;
 SCIP_CALL_ABORT( SCIPsetConsSeparated( scip , obj_aux_con , a ) );
 SCIP_CALL_ABORT( SCIPsetConsEnforced( scip , obj_aux_con , a ) );
 SCIP_CALL_ABORT( SCIPsetConsChecked( scip , obj_aux_con , a ) );
 SCIP_CALL_ABORT( SCIPsetConsPropagated( scip , obj_aux_con , a ) );
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::drop_qobj_cons( void )
{
 if( obj_cut_cons.empty() && ( ! obj_eig_con ) )
  return;
 if( keeps_search() ) {  // a new problem [see the class]
  f_reset = true;
  return;
  }
 if( SCIPisTransformed( scip ) )
  SCIP_CALL_ABORT( SCIPfreeTransform( scip ) );
 for( auto con : obj_cut_cons )
  SCIP_CALL_ABORT( SCIPdelCons( scip , con ) );
 obj_cut_cons.clear();
 if( obj_eig_con ) {
  SCIP_CALL_ABORT( SCIPdelCons( scip , obj_eig_con ) );
  obj_eig_con = nullptr;
  set_aux_con_active( true );
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::make_qobj_cut(
	      const std::vector< std::tuple< int , int , double > > & terms ,
	      const std::map< SCIP_VAR * , int > & pos , bool separable ,
	      double tol )
{
 // in the variables of the quadratic part, s z >= x' M x with M positive
 // semidefinite and s = 1 in a minimization, s = -1 in a maximization, and
 // the objective of the minimization is s z + ( s c )' x; the cuts are the
 // gradient cuts s z >= 2 p' M x - p' M p at x0 = - M^+ ( s c ) / 2 and at
 // x0 +- s_k u / sqrt( l ) for each eigenvalue l > 0 of M, eigenvector u
 // and s_k in QObjCutScales [see the class]
 const int m = pos.size();
 if( ( m == 0 ) || ( ( ! separable ) && ( m > QObjCutMaxVars ) ) )
  return;

 const double s = objsense == -1 ? -1 : 1;
 Eigen::VectorXd sc( m );
 std::vector< SCIP_VAR * > var( m );
 for( const auto & [ v , i ] : pos ) {
  var[ i ] = v;
  sc( i ) = s * SCIPvarGetObj( v );
  }

 // the eigenvalues l > 0 and the eigenvectors of M: of a diagonal one,
 // those of the variables with an infinite bound only, the others keeping
 // the solutions of the LP bounded by themselves
 std::vector< double > ls;
 std::vector< Eigen::VectorXd > us;
 Eigen::MatrixXd M;
 if( separable ) {
  Eigen::VectorXd d = Eigen::VectorXd::Zero( m );
  for( const auto & [ i , j , v ] : terms )
   d( i ) += v;
  for( int i = 0 ; i < m ; ++i )
   if( d( i ) > tol ) {
    ls.push_back( d( i ) );
    us.push_back( Eigen::VectorXd::Unit( m , i ) );
    }
  }
 else {
  M = Eigen::MatrixXd::Zero( m , m );
  for( const auto & [ i , j , v ] : terms )
   M( i , j ) += v;
  const Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd > es( M );
  if( es.info() != Eigen::Success )
   return;
  const double etol = std::max( tol , 1e-9 * es.eigenvalues().maxCoeff() );
  for( int k = 0 ; k < m ; ++k )
   if( es.eigenvalues()( k ) > etol ) {
    ls.push_back( es.eigenvalues()( k ) );
    us.push_back( es.eigenvectors().col( k ) );
    }
  make_qobj_eig( es , var , s );
  }

 // w = M x0 = - P ( s c ) / 2 and x0' M x0, P the projection on the range
 Eigen::VectorXd w = Eigen::VectorXd::Zero( m );
 double x0Mx0 = 0;
 std::vector< double > uw( ls.size() );
 for( std::size_t k = 0 ; k < ls.size() ; ++k ) {
  uw[ k ] = - us[ k ].dot( sc ) / 2;
  w += uw[ k ] * us[ k ];
  x0Mx0 += uw[ k ] * uw[ k ] / ls[ k ];
  }

 // at p = x0 + t u, M p = w + t l u and p' M p = x0' M x0 + 2 t u' w +
 // t^2 l
 const auto add_cut = [ & ]( const Eigen::VectorXd & g , double pMp ) {
  std::vector< SCIP_VAR * > cv( 1 , obj_aux_var );
  std::vector< double > cc( 1 , s );
  for( int i = 0 ; i < m ; ++i )
   if( g( i ) != 0 ) {
    cv.push_back( var[ i ] );
    cc.push_back( - 2 * g( i ) );
    }
  if( cv.size() == 1 )  // s z >= x' M x >= 0 says it already
   return;
  SCIP_CONS * con = nullptr;
  SCIP_CALL_ABORT( SCIPcreateConsBasicLinear( scip , & con , "aux_qobj_cut" ,
					      cv.size() , cv.data() ,
					      cc.data() , - pMp ,
					      SCIPinfinity( scip ) ) );
  SCIP_CALL_ABORT( SCIPaddCons( scip , con ) );
  obj_cut_cons.push_back( con );
  SCIP_CALL_ABORT( SCIPreleaseCons( scip , & con ) );
  };

 add_cut( w , x0Mx0 );
 for( std::size_t k = 0 ; k < ls.size() ; ++k ) {
  if( separable ) {
   int i = 0;
   us[ k ].maxCoeff( & i );
   if( ( SCIPvarGetLbOriginal( var[ i ] ) > - SCIPinfinity( scip ) ) &&
       ( SCIPvarGetUbOriginal( var[ i ] ) < SCIPinfinity( scip ) ) )
    continue;
   }
  for( double sk : QObjCutScales )
   for( double tk : { - sk , sk } ) {
    tk /= std::sqrt( ls[ k ] );
    add_cut( w + tk * ls[ k ] * us[ k ] ,
	     x0Mx0 + 2 * tk * uw[ k ] + tk * tk * ls[ k ] );
    }
  }
 }

/*--------------------------------------------------------------------------*/

void SCIPMILPSolver::make_qobj_eig(
	      const Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd > & es ,
	      const std::vector< SCIP_VAR * > & var , double s )
{
 // SCIP proves convex a sum of squares of linear forms, but not a
 // non-separable quadratic (which takes it LAPACK): this is written as
 // s z >= sum_k l_k ( u_k' x )^2, l_k > 0 and u_k the eigenvalues and the
 // eigenvectors of M, with the powers of sums not expanded, in place of
 // obj_aux_con, which stays out of the problem
 const int m = var.size();
 SCIP_CALL_ABORT( SCIPsetIntParam( scip , "expr/pow/expandmaxexponent" ,
				   1 ) );
 std::vector< SCIP_EXPR * > vx( m );
 for( int i = 0 ; i < m ; ++i )
  SCIP_CALL_ABORT( SCIPcreateExprVar( scip , & vx[ i ] , var[ i ] ,
				      nullptr , nullptr ) );
 std::vector< SCIP_EXPR * > terms( 1 );
 std::vector< double > coef( 1 , s );
 SCIP_CALL_ABORT( SCIPcreateExprVar( scip , & terms[ 0 ] , obj_aux_var ,
				     nullptr , nullptr ) );
 std::vector< double > uk( m );
 for( int k = 0 ; k < m ; ++k ) {
  const double l = es.eigenvalues()( k );
  if( l <= 0 )
   continue;
  for( int i = 0 ; i < m ; ++i )
   uk[ i ] = es.eigenvectors()( i , k );
  SCIP_EXPR * lin = nullptr;
  SCIP_EXPR * sq = nullptr;
  SCIP_CALL_ABORT( SCIPcreateExprSum( scip , & lin , m , vx.data() ,
				      uk.data() , 0 , nullptr , nullptr ) );
  SCIP_CALL_ABORT( SCIPcreateExprPow( scip , & sq , lin , 2 , nullptr ,
				      nullptr ) );
  SCIP_CALL_ABORT( SCIPreleaseExpr( scip , & lin ) );
  terms.push_back( sq );
  coef.push_back( - l );
  }
 SCIP_EXPR * root = nullptr;
 SCIP_CALL_ABORT( SCIPcreateExprSum( scip , & root , terms.size() ,
				     terms.data() , coef.data() , 0 ,
				     nullptr , nullptr ) );
 SCIP_CONS * eig = nullptr;
 SCIP_CALL_ABORT( SCIPcreateConsBasicNonlinear( scip , & eig ,
						"aux_qobj_eig" , root , 0 ,
						SCIPinfinity( scip ) ) );
 SCIP_CALL_ABORT( SCIPaddCons( scip , eig ) );
 obj_eig_con = eig;
 SCIP_CALL_ABORT( SCIPreleaseCons( scip , & eig ) );
 SCIP_CALL_ABORT( SCIPreleaseExpr( scip , & root ) );
 for( auto & e : terms )
  SCIP_CALL_ABORT( SCIPreleaseExpr( scip , & e ) );
 for( auto & e : vx )
  SCIP_CALL_ABORT( SCIPreleaseExpr( scip , & e ) );
 set_aux_con_active( false );
 }

/*--------------------------------------------------------------------------*/
// Methods to add a callback in SCIPMILPSolver

/*--------------------------------------------------------------------------*/
/*------------------------------ DATA STRUCTURES ---------------------------*/
/*--------------------------------------------------------------------------*/

/** constraint data for lazy constraints */
struct SCIP_ConsData
{
   SCIP_Bool new_cut; // Parameter used to tell if the constraint handler found
                      // with the CHECK function a possible cut
};

/*--------------------------------------------------------------------------*/

/** creates and captures a lazy constraint with all its constraint 
 *  flags set to their default values */
SCIP_RETCODE SCIPMILPSolver::SCIPcreateSCIPMILPSolver_basiccb(
   SCIP*        scip,               /**< SCIP data structure */
   SCIP_CONS**  cons,               /**< pointer to hold the created
                                         constraint */
   const char*  name,               /**< name of constraint */
   const char*  Conhdlr_name,       /**< name of constraint handler */
   std::vector< SCIP_VAR * > vars,  /**< SCIP vars */
   SCIP_Bool    separate,           /**< should the constraint be 
                                        separated during LP processing? */
   SCIP_Bool    enforce,            /**< should the constraint be enforced 
                                         during node processing? */
   SCIP_Bool    check               /**< should the constraint be checked 
                                         for feasibility? */
   ) {
   SCIP_CALL( SCIPcreateSCIPMILPSolver_cb(scip, cons, name, Conhdlr_name, vars,
         FALSE, separate, enforce, check, FALSE, FALSE, FALSE, TRUE, TRUE) );

   return( SCIP_OKAY );
}

/*--------------------------------------------------------------------------*/

/** creates and captures a constraint used which will be used as a separator */
 SCIP_RETCODE SCIPMILPSolver::SCIPcreateSCIPMILPSolver_cb(
   SCIP*        scip,               /**< SCIP data structure */
   SCIP_CONS**  cons,              /**< pointer to hold the created 
                                        constraint */
   const char*  name,               /**< name of constraint */
   const char*  Conhdlr_name,        /**< name of constraint handler */
   std::vector< SCIP_VAR * > vars,   /**< SCIP vars */
   SCIP_Bool    initial,            /**< should the LP relaxation of 
                                        constraint be in the initial LP? */
   SCIP_Bool    separate,           /**< should the constraint be 
                                        separated during LP processing? */
   SCIP_Bool    enforce,            /**< should the constraint be enforced 
                                        during node processing? */
   SCIP_Bool    check,              /**< should the constraint be checked 
                                        for feasibility? */
   SCIP_Bool    propagate,          /**< should the constraint be propagated 
                                        during node processing? */
   SCIP_Bool    local,              /**< is constraint only valid locally? */
   SCIP_Bool    modifiable,         /**< is constraint modifiable (subject 
                                        to column generation)? */
   SCIP_Bool    dynamic,            /**< is constraint dynamic? */
   SCIP_Bool    removable           /**< should the constraint be removed 
                                        from the LP due to aging or cleanup? */
   ) {
   
   SCIP_CONSHDLR* conshdlr;
   SCIP_CONSDATA* consdata = nullptr;
   int nvars;

   /* find the subtour constraint handler */
   conshdlr = SCIPfindConshdlr(scip, Conhdlr_name);
   if( conshdlr == NULL )
   {
      SCIPerrorMessage("scipmilpsolver constraint handler not found\n");
      return( SCIP_PLUGINNOTFOUND );
   }

   /* create constraint data */
   SCIP_CALL( SCIPallocBlockMemory(scip, &consdata) ); /*lint !e530*/

   consdata->new_cut = FALSE;

   /* create constraint */
   SCIP_CALL( SCIPcreateCons(scip, cons, name, conshdlr, consdata, initial, 
         separate, enforce, check, propagate, local, modifiable, dynamic, 
         removable, FALSE) );

   return( SCIP_OKAY );
}

/*--------------------------------------------------------------------------*/
/*--------- End Methods related to Class SCIPMILPSolver.cpp ----------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------ Begin Methods related to Class SCIPMILPSolver_CBK.cpp -------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*---------------------------- DEFINITIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

/* fundamental constraint handler properties */
#define CONSHDLR_NAME          "SCIPMILPSolver_CBK"
#define CONSHDLR_DESC          "Constraint handler for SCIPMILPSolver. This \
particular class will provide callback method inside a SCIPMILPSolver object, \
allowing it to generate lazy constraints. "
#define CONSHDLR_ENFOPRIORITY  -2000000  // priority of the constraint handler
                                    // for constraint enforcing (only deals
                                    // with valid integer solutions)
#define CONSHDLR_CHECKPRIORITY -2000000  // priority of the constraint handler
                                    // for checking feasibility (only deals
                                    // with valid integer solutions)
#define CONSHDLR_EAGERFREQ     -1   // frequency for using all instead of only 
                                    // the useful constraints in separation,
                                    //propagation and enforcement
#define CONSHDLR_NEEDSCONS     TRUE // should the constraint handler be
                                    // skipped, if no constraints are
                                    // available? 
#define CONSHDLR_SEPAPRIORITY  -2000000  // priority of the constraint handler
                                     // for separation
#define CONSHDLR_SEPAFREQ      1     // frequency for separating cuts; zero 
                                     // means to separate only in the root node
#define CONSHDLR_DELAYSEPA     FALSE // should separation method be delayed, if
                                     // other separators found cuts?
#define CONSHDLR_PROPFREQ      -1    // frequency for propagating domains; 
                                     // zero means only preprocessing
                                     // propagation
#define CONSHDLR_DELAYPROP     FALSE // should propagation method be delayed, 
                                     // if other propagators found reductions?
#define CONSHDLR_PROP_TIMING   SCIP_PROPTIMING_BEFORELP 
#define CONSHDLR_PRESOLTIMING  SCIP_PRESOLTIMING_MEDIUM 
#define CONSHDLR_MAXPREROUNDS  -1    // maximal number of presolving rounds the
                                     // constraint handler participates in 
                                     // (-1: no limit) */

/*--------------------------------------------------------------------------*/
/*------------------------- CONSTRUCTOR AND DESTRUCTOR ---------------------*/
/*--------------------------------------------------------------------------*/

SCIPMILPSolver_CBK::SCIPMILPSolver_CBK( SCIP* scip,
    SMSpp_di_unipi_it::SCIPMILPSolver* scipmilpsolver,
    unsigned char CutSepPar
    ) : ObjConshdlr( scip , CONSHDLR_NAME , CONSHDLR_DESC,
         CONSHDLR_SEPAPRIORITY,
         CONSHDLR_ENFOPRIORITY, CONSHDLR_CHECKPRIORITY, CONSHDLR_SEPAFREQ, 
         CONSHDLR_PROPFREQ, CONSHDLR_EAGERFREQ , CONSHDLR_MAXPREROUNDS,
         CONSHDLR_DELAYSEPA, CONSHDLR_DELAYPROP, CONSHDLR_NEEDSCONS,
         CONSHDLR_PROP_TIMING, CONSHDLR_PRESOLTIMING ),
        parent_scipmilpsolver( scipmilpsolver ), // set parent scipmilpsolver
        DepthPar( CutSepPar )
   { }

/*--------------------------------------------------------------------------*/
/*--------------------------------- LOCAL METHODS --------------------------*/
/*--------------------------------------------------------------------------*/

/** local method used to perform the separation within the constraint handler.
*
*  The method is called from the verify_separation or scipmilpsolver_separation
*  function, in order to create the structures to add a lazy
*  constraint/user cut.
*/
 static SCIP_RETCODE perform_separation( 
   SCIP*                 scip,                        /* SCIP data structure */
   SCIP_CONSHDLR*        conshdlr,                    /* the constraint handler
                                                        itself */
   SMSpp_di_unipi_it::SCIPMILPSolver* scipmilpsolver, /* the milpsolver model
                                                       * from which the conhdlr
                                                       * has been called */
   SCIP_CONS**           conss,                       /* array of constraints 
                                                       * to process */
   SCIP_SOL*             sol,                         /* primal solution that
                                                       * should be separated */
   SCIP_Bool             enforce,                     /* whether we are in 
                                                       *enforcing */
   SCIP_RESULT*          result,                      /* pointer to store the
                                                       * result of the
                                                       * separation call */
	std::vector< int >   & rmatbeg ,
	std::vector< int >   & rmatind ,
	std::vector< double > & rmatval ,
	std::vector< double > & rhs ,
  std::vector< double > & lhs
   )
 {
 // get variables data from the scipmilpsolver 
 /** NOTE: This is essential, because using SCIPMILPSolver we are adding
  * auxiliary variables which don't have to be considered in the
  * computation of the best solution. */
 const auto & scip_vars = scipmilpsolver->get_SCIP_var();
 const int nvars = scip_vars.size();

 // get the feasible solution, before the mutex that an error would leave
 // locked
 std::vector< double > x( nvars );
 SCIP_CALL( SCIPgetSolVals( scip , sol , nvars ,
                            const_cast< SCIP_VAR ** >( scip_vars.data() ) ,
                            x.data() ) );

 // this is a critical section where different SCIP threads may compete
 // for access to the Block: ensure mutual exclusion
 scipmilpsolver->set_f_cb_mutex();

 // the Block and the mutex are given back also if an exception comes first,
 // which goes up to guarded(), in the callback of SCIP, where it stops
 try {
  // write it in the Variable of the Block
  scipmilpsolver->write_var_solution( x );

  // now perform the lazy constraint separation with the right Configuration

  if( enforce == FALSE ) {
   // Adding a user cut
   int depth;
   depth = SCIPgetSubscipDepth( scip ); // find the depth of the current node

   scipmilpsolver->perform_separation(
    scipmilpsolver->get_cfg( depth ? 1 : 0 ) ,
    rmatbeg , rmatind , rmatval , rhs , lhs );
   }
  else{
   // Adding a lazy constraint
   scipmilpsolver->perform_separation(
    scipmilpsolver->get_cfg( 2 ) ,
    rmatbeg , rmatind , rmatval , rhs , lhs );
   }
  }
 catch( ... ) {
  scipmilpsolver->unset_f_cb_mutex();
  throw;
  }

 // critical section ends here, release the mutex
 scipmilpsolver->unset_f_cb_mutex();

 return( SCIP_OKAY );
}

/** local method used to check if a user cut/lazy constraint exists
*
*  The method is called from the scip_check function, in order to state if a 
*  lazy constraint/user cut is available and can be added. 
*/
 static SCIP_RETCODE verify_separation( 
   SCIP*                 scip,                        /* SCIP data structure */
   SCIP_CONSHDLR*        conshdlr,                    /* the constraint handler
                                                        itself */
   SMSpp_di_unipi_it::SCIPMILPSolver* scipmilpsolver, /* the milpsolver model
                                                       * from which the conhdlr
                                                       * has been called */
   SCIP_CONS**           conss,                       /* array of constraints 
                                                       * to process */
   SCIP_SOL*             sol,                         /* primal solution that
                                                       * should be separated */
   SCIP_Bool             enforce,                     /* whether we are in 
                                                       *enforcing */
   SCIP_RESULT*          result                       /* pointer to store the
                                                       * result of the
                                                       * separation call */
   )
 {
 assert(result != NULL);

 // get all required structures
 SCIP_CONSDATA* consdata;

 consdata = SCIPconsGetData(conss[0]);
 assert(consdata != NULL);

 // now perform the lazy constraint separation with the right Configuration
 std::vector< int > rmatbeg;
 std::vector< int > rmatind;
 std::vector< double > rmatval;
 std::vector< double > rhs;
 std::vector< double > lhs;

 SCIP_CALL( perform_separation( scip , conshdlr , scipmilpsolver , conss ,
                                sol , enforce , result , rmatbeg , rmatind ,
                                rmatval , rhs , lhs ) );

 // Understand if any user cut/ lazy constraint are available
 if( ! rhs.empty() ) {
    // at least acutting plane has been found
    *result = SCIP_INFEASIBLE;
  }
 else{
    // the solution is already feasible
    *result = SCIP_FEASIBLE;
 }

 return( SCIP_OKAY );
}


/** local method used to add a lazy constraint or a user cut
*
*  The method is called from a ENFOLP/SEPALP, respectively to add a new
*  lazy constraint or a user cut to the model. The type of constraint is
*  specified with the 'enforce' parameter.
*/
 static
 SCIP_RETCODE scipmilpsolver_separation( 
   SCIP*                 scip,                        /* SCIP data structure */
   SCIP_CONSHDLR*        conshdlr,                    /* the constraint handler
                                                        itself */
   SMSpp_di_unipi_it::SCIPMILPSolver* scipmilpsolver, /* the milpsolver model
                                                       * from which the conhdlr
                                                       * has been called */
   SCIP_CONS**           conss,                       /* array of constraints 
                                                       * to process */
   SCIP_SOL*             sol,                         /* primal solution that
                                                       * should be separated */
   SCIP_Bool             enforce,                     /* whether we are in 
                                                       *enforcing */
   SCIP_RESULT*          result                       /* pointer to store the
                                                       * result of the
                                                       * separation call */
   )
 {
 assert(result != NULL);

 // get all required structures
 SCIP_CONSDATA* consdata;

 consdata = SCIPconsGetData(conss[0]);
 assert(consdata != NULL);

 // get variables data from the scipmilpsolver 
 /** NOTE: This is essential, because using SCIPMILPSolver we are adding
  * auxiliary variables which don't have to be considered in the
  * computation of the best solution. */
 const auto & scip_vars = scipmilpsolver->get_SCIP_var();

 // now perform the lazy constraint separation with the right Configuration
 std::vector< int > rmatbeg;
 std::vector< int > rmatind;
 std::vector< double > rmatval;
 std::vector< double > rhs;
 std::vector< double > lhs;

 SCIP_CALL( perform_separation( scip , conshdlr , scipmilpsolver , conss ,
                                sol , enforce , result , rmatbeg , rmatind ,
                                rmatval , rhs , lhs ) );
                    
 if( rhs.empty() ){
  *result = enforce ? SCIP_FEASIBLE : SCIP_DIDNOTFIND;
  return( SCIP_OKAY );
 }

 assert(rmatbeg.size() == rhs.size() + 1);

 // if any lazy constraint/user cut was generated, add them
 if( ! rhs.empty() )
   for( int c = 0; c < (int) rhs.size(); ++c ){
      SCIP_ROW* row;
      SCIP_CALL( SCIPcreateEmptyRowConshdlr( scip, &row, conshdlr, 
                     "scipmilpsolver_cut", lhs[ c ] , rhs[ c ], 
                     FALSE, FALSE, FALSE) );

      SCIP_CALL( SCIPcacheRowExtensions(scip, row) );

      int nnz; // number of nonzero coefficients in the actual lazy constraint
      int beg_idx = rmatbeg[c]; // idx from where new coefficients begin 
      int end_idx = rmatbeg[c + 1];
      nnz = end_idx - beg_idx;
         
      /* retrieve number of nonzero
      if( c < rhs.size() - 1)
         nnz = rmatbeg[ c + 1 ] - rmatbeg[ c ]; 
      else
         nnz = rmatind.size() - rmatbeg[ c ];*/

      for( int counter = 0 ; counter < nnz ; ++counter ) {
         int var_idx = rmatind[ beg_idx + counter ];

         SCIP_CALL( SCIPaddVarToRow( scip , row , scip_vars[ var_idx ] , 
                        rmatval[ beg_idx + counter ] ) );
         }

      SCIP_CALL( SCIPflushRowExtensions(scip, row) );
      //SCIP_CALL( SCIPprintRow(scip, row, NULL));

      // Add violated cut. If we are enforcing, then this is enough to add 
      // the cut. Otherwise (we are separating), we check whether the
      // cut is efficacious.
      SCIP_Bool efficacious;

      if( enforce ){
        efficacious = TRUE;
      }
      else if( sol != nullptr ){
        efficacious = SCIPisCutEfficacious(scip, sol, row);
      }
      else{
        /* sol == NULL means current LP solution */
        efficacious = SCIPisCutEfficacious(scip, nullptr, row);
      }

      if( efficacious ) {
         SCIP_Bool infeasible;
         SCIP_CALL( SCIPaddRow( scip , row , FALSE , &infeasible) );
         if( infeasible )
            *result = SCIP_CUTOFF;
         else
            *result = SCIP_SEPARATED;
         }
      
      SCIP_CALL( SCIPreleaseRow(scip, &row) );
      }
   else
    {
      if( enforce )
          *result = SCIP_FEASIBLE;
      else
          *result = SCIP_DIDNOTFIND;
    }

   return( SCIP_OKAY );
}

/** runs \p body, a callback of the constraint handler, so that no exception
 * crosses SCIP: one is kept by keep_cb_exception(), which interrupts SCIP,
 * and \p result is then \p failed, as it is with no call once one has been
 * kept. */

 template< class F >
 static SCIP_RETCODE guarded( SMSpp_di_unipi_it::SCIPMILPSolver * solver ,
                              SCIP_RESULT * result , SCIP_RESULT failed ,
                              F && body ) noexcept
 {
 if( ! solver->cb_failed() )
  try {
   return( body() );
   }
  catch( ... ) {
   solver->keep_cb_exception();
   }

 *result = failed;
 return( SCIP_OKAY );
 }

/*--------------------------------------------------------------------------*/
/*------------------- CALLBACK METHODS OF CONSTRAINT HANDLER ---------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/

/** constraint enforcing method of constraint handler for LP solutions */
SCIP_DECL_CONSENFOLP(SCIPMILPSolver_CBK::scip_enfolp)
{
   assert(result != nullptr);

   *result = SCIP_FEASIBLE;

   return( guarded( parent_scipmilpsolver , result , SCIP_INFEASIBLE ,
                    [ & ] { return( scipmilpsolver_separation(
                              scip , conshdlr , parent_scipmilpsolver ,
                              conss , nullptr , TRUE , result ) ); } ) );
}

/*--------------------------------------------------------------------------*/

/** separation method of constraint handler for LP solution */
SCIP_DECL_CONSSEPALP(SCIPMILPSolver_CBK::scip_sepalp)
{
 assert( result != NULL );

 int depth;
 depth = SCIPgetDepth(scip);

 // if we are at a depth for which separation is not enabled
 if( ( ( ! depth ) && ( ! ( DepthPar & 1 ) ) ) ||
   ( depth && ( ! ( DepthPar & 2 ) ) ) ){
    *result = SCIP_DIDNOTRUN;
    return( SCIP_OKAY );
  }

 return( guarded( parent_scipmilpsolver , result , SCIP_DIDNOTRUN ,
                  [ & ] { return( scipmilpsolver_separation(
                            scip , conshdlr , parent_scipmilpsolver ,
                            conss , nullptr , FALSE , result ) ); } ) );
}

/*--------------------------------------------------------------------------*/

/** constraint enforcing method of constraint handler for pseudo solutions */
SCIP_DECL_CONSENFOPS(SCIPMILPSolver_CBK::scip_enfops)
{  /*lint --e{715}*/
   *result = SCIP_SOLVELP;
   return( SCIP_OKAY );
}

/** feasibility check method of constraint handler for primal solutions */
SCIP_DECL_CONSCHECK(SCIPMILPSolver_CBK::scip_check)
{  /*lint --e{715}*/

   return( guarded( parent_scipmilpsolver , result , SCIP_INFEASIBLE ,
                    [ & ] { return( verify_separation(
                              scip , conshdlr , parent_scipmilpsolver ,
                              conss , sol , TRUE , result ) ); } ) );
}

/** variable rounding lock method of constraint handler */
SCIP_DECL_CONSLOCK(SCIPMILPSolver_CBK::scip_lock)
{  /*lint --e{715}*/

 // get variables data from the scipmilpsolver 
 /** NOTE: This is essential, because using SCIPMILPSolver we are adding
  * auxiliary variables which don't have to be considered in the
  * computation of the best solution. */
 const auto & scip_vars = parent_scipmilpsolver->get_SCIP_var();
 const int nvars = scip_vars.size();

 for( int i = 0; i < nvars; i++) {
     SCIP_CALL( SCIPaddVarLocksType(scip, scip_vars[ i ], locktype,
                                    nlockspos + nlocksneg,
                                    nlockspos + nlocksneg) );
   }

 return( SCIP_OKAY );
}

/** transforms constraint data into data belonging to the transformed
 *  problem */
SCIP_DECL_CONSTRANS(SCIPMILPSolver_CBK::scip_trans) {
   SCIP_CONSDATA* sourcedata;
   SCIP_CONSDATA* targetdata = NULL;

   sourcedata = SCIPconsGetData(sourcecons);
   assert( sourcedata != NULL );

   SCIP_CALL( SCIPallocBlockMemory(scip, &targetdata) );
   targetdata->new_cut = FALSE;

   /* create target constraint */
   SCIP_CALL( SCIPcreateCons(scip, targetcons, SCIPconsGetName(sourcecons),
         conshdlr, targetdata, SCIPconsIsInitial(sourcecons),
         SCIPconsIsSeparated(sourcecons), SCIPconsIsEnforced(sourcecons),
         SCIPconsIsChecked(sourcecons), SCIPconsIsPropagated(sourcecons),
         SCIPconsIsLocal(sourcecons), SCIPconsIsModifiable(sourcecons),
         SCIPconsIsDynamic(sourcecons), SCIPconsIsRemovable(sourcecons),
         SCIPconsIsStickingAtNode(sourcecons)) );

   return( SCIP_OKAY );
}

/** frees specific constraint data */
SCIP_DECL_CONSDELETE(SCIPMILPSolver_CBK::scip_delete) {  /*lint --e{715}*/
   
   assert(consdata != NULL);
   SCIPfreeBlockMemory(scip, consdata);

   return( SCIP_OKAY );
}

/*--------------------------------------------------------------------------*/
/*----------- End Methods related to Class SCIPMILPSolver_CBK.cpp ----------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*--------------------- End File SCIPMILPSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
