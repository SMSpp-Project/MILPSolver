/*--------------------------------------------------------------------------*/
/*------------------------- File GRBMILPSolver.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the GRBMILPSolver class.
 *
 * \author Enrico Calandrini \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; Enrico Calandrini, Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <queue>
#include <iostream>
#include <map>
#include <numeric>
#include <thread>
#include <utility>

#include <LinearFunction.h>

#include <QuadFunction.h>

#include "GRBMILPSolver.h"

#include "GRBMILPSolverAPI.h"

#ifdef MILPSolver_DEBUG
 #define DEBUG_LOG( stuff ) std::cout << "[MILPSolver DEBUG] " << stuff
#else
 #define DEBUG_LOG( stuff )
#endif

// include the proper GUROBI parameter mapping
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( GRBMILPSolver_PARS , _maps.h ) )

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

// the functions and the constants of Gurobi [see GRBMILPSolverAPI.h]
using namespace SMSpp_di_unipi_it::GRBMILPSolverAPI;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// how many times the start of the environment is attempted
/** How many times the start of the Gurobi environment is attempted when the
 * license service refuses it for a transient reason, the wait between two
 * attempts doubling up to 30 seconds. */

constexpr unsigned int GRBenvTrials = 8;

/// how many times an optimization refused by the license service is attempted
/** How many times GRBoptimize() is attempted when the license service
 * refuses it, the wait between two attempts doubling up to 30 seconds, so
 * about 6 minutes in all. A session of the same license held by another
 * machine lasts until that machine closes it or its token expires, which
 * takes minutes, hence the patience is longer than that of GRBenvTrials. */

constexpr unsigned int GRBoptTrials = 16;

/// true if a Gurobi error means that the license service refused the request
bool is_license_refusal( int status )
{
 return( ( status == GRB_ERROR_NO_LICENSE ) ||
         ( status == GRB_ERROR_NETWORK ) ||
         ( status == GRB_ERROR_JOB_REJECTED ) ||
         ( status == GRB_ERROR_CSWORKER ) ||
         ( status == GRB_ERROR_CLOUD ) ||
         ( status == GRB_ERROR_SECURITY ) );
 }

/// GRBoptimize(), repeated while the license service refuses the request
/** The license service can refuse an optimization in the middle of a run,
 * when the token of the session is renewed and the license has as many
 * sessions open elsewhere as it allows. Nothing is wrong with the model, and
 * a single refusal would otherwise make the Solver fail, and with it a
 * computation that may have been running for hours, so the call is repeated
 * [see GRBoptTrials], waiting longer and longer in between but never beyond
 * the time limit of the model, a solve given a few seconds being otherwise
 * kept for minutes; the returned value is that of the last attempt. The
 * simplex and barrier iterations of the solve are added to iter. */

int optimize( GRBmodel * model , long & iter )
{
 double limit = GRB_INFINITY;
 GRBgetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_TIMELIMIT , & limit );
 const auto start = std::chrono::steady_clock::now();

 for( unsigned int trial = 0 ; ; ) {
  int status = GRBoptimize( model );
  bool done = ( ! is_license_refusal( status ) ) ||
              ( ++trial >= GRBoptTrials );
  std::chrono::seconds wait( 0 );
  if( ! done ) {
   wait = std::chrono::seconds( std::min( 1u << ( trial - 1 ) , 30u ) );
   const std::chrono::duration< double > elapsed =
    std::chrono::steady_clock::now() - start;
   done = ( elapsed + wait ).count() > limit;
   }

  if( done ) {
   double simplex = 0;
   int barrier = 0;
   if( ! GRBgetdblattr( model , GRB_DBL_ATTR_ITERCOUNT , & simplex ) )
    iter += long( simplex );
   if( ! GRBgetintattr( model , GRB_INT_ATTR_BARITERCOUNT , & barrier ) )
    iter += barrier;
   return( status );
   }

  if( trial == 1 )
   std::cerr << "GRBMILPSolver::compute: warning: the license service "
                "refused the request [GUROBI error " << status
             << "], trying again" << std::endl;

  std::this_thread::sleep_for( wait );
  }
 }

/*--------------------------------------------------------------------------*/
/// true if the version of Gurobi has the parameter, otherwise false with a
/// warning: the parameters of GRBMILPSolver may be those of a more recent
/// version than the one of the library [see GRBMILPSolver_PARS]

bool has_par( GRBenv * e , const std::string & name )
{
 if( GRBgetparamtype( e , name.c_str() ) >= 0 )
  return( true );

 std::cerr << "GRBMILPSolver::set_par: warning: this version of Gurobi has "
              "no parameter " << name << ", which is ignored" << std::endl;
 return( false );
 }

/*--------------------------------------------------------------------------*/

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------- FACTORY MANAGEMENT ----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( GRBMILPSolver );

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::static_initialization( void )
{
 SMSpp_set_usable( "GRBMILPSolver" , [] {
   // whether the environment could not be started, once for the process:
   // starting it waits for the license service as the constructor does,
   // which is too long to be repeated at each question
   static bool refused = false;

   std::lock_guard< std::mutex > lock( f_env_mutex );
   if( std::string error ; ! GRBMILPSolverAPI::load( error ) )
    return( false );
   if( f_shared_env )
    return( true );
   if( refused )
    return( false );

   // the environment started here is the one that the next GRBMILPSolver
   // takes, as it would have started it [see f_env_users]
   int status = 0;
   f_shared_env = start_env( status );
   refused = ! f_shared_env;
   return( ! refused );
   } );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- FUNCTIONS ----------------------------------*/
/*--------------------------------------------------------------------------*/

int GRBMILPSolver_callback( GRBmodel * model , void * cbdata , int where ,
			    void * usrdata )
{
 // just defer to the class method
 return( static_cast< GRBMILPSolver * >( usrdata
					 )->callback( model , cbdata , where )
	 );
 }

thread_local GRBMILPSolver::CallbackFrame GRBMILPSolver::f_cb_frame;

/*--------------------------------------------------------------------------*/
/*------------------------- THE SHARED ENVIRONMENT -------------------------*/
/*--------------------------------------------------------------------------*/

std::map< GRBenv * , unsigned int > GRBMILPSolver::f_env_users;
GRBenv * GRBMILPSolver::f_shared_env = nullptr;
std::mutex GRBMILPSolver::f_env_mutex;

/*--------------------------------------------------------------------------*/

GRBenv * GRBMILPSolver::start_env( int & status , double limit )
{
 const auto start = std::chrono::steady_clock::now();
 GRBenv * e = nullptr;
 if( ( status = GRBemptyenv( & e ) ) )
  return( nullptr );

 // starting the environment prints the license parameters and banner, once
 // per process: off while it starts, on again after, so that the log of the
 // models is as before
 GRBsetintparam( e , GRB_INT_PAR_OUTPUTFLAG , 0 );

 // starting the environment contacts the license service, which can refuse
 // the request for reasons that have nothing to do with this process (the
 // network, or too many sessions of the same license at the same moment);
 // since a refusal here kills a computation that may have been running for
 // hours, the request is repeated a few times before giving up, but never
 // beyond the given limit
 for( unsigned int trial = 0 ; ( status = GRBstartenv( e ) ) ; ) {
  const std::chrono::seconds wait(
                     std::min( 1u << std::min( trial , 5u ) , 30u ) );
  const std::chrono::duration< double > elapsed =
   std::chrono::steady_clock::now() - start;
  if( ( ++trial >= GRBenvTrials ) || ( ! is_license_refusal( status ) ) ||
      ( ( elapsed + wait ).count() > limit ) ) {
   GRBfreeenv( e );
   return( nullptr );
   }

  std::this_thread::sleep_for( wait );
  }

 GRBsetintparam( e , GRB_INT_PAR_OUTPUTFLAG , 1 );
 return( e );

 }  // end( GRBMILPSolver::start_env )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::release_env( GRBenv * e )
{
 auto it = f_env_users.find( e );
 if( ( it == f_env_users.end() ) || ( --it->second > 0 ) )
  return;

 f_env_users.erase( it );
 GRBfreeenv( e );
 if( e == f_shared_env )
  f_shared_env = nullptr;

 }  // end( GRBMILPSolver::release_env )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::move_to_new_env( double limit )
{
 if( ! model )
  return( false );

 std::lock_guard< std::mutex > lock( f_env_mutex );

 // a new environment unless another Solver has already made one since
 // this one got its own
 if( ( env == f_shared_env ) || ( ! f_shared_env ) ) {
  int status = 0;
  auto fresh = start_env( status , limit );
  if( ! fresh ) {
   std::cerr << "GRBMILPSolver::move_to_new_env: warning: starting a new "
                "environment returned with status " << status << std::endl;
   return( false );
   }
  f_shared_env = fresh;
  }

 GRBmodel * copy = nullptr;
 if( GRBcopymodeltoenv( model , f_shared_env , & copy ) || ( ! copy ) )
  return( false );

 // the copy has the parameters of the new environment: those of the model,
 // i.e., the ones of this Solver and those that compute() has changed for
 // the solve under way, are given to it one by one
 // (silently: OutputFlag, which makes GUROBI print each change, is off
 // meanwhile and given last)
 auto from = GRBgetenv( model );
 auto to = GRBgetenv( copy );
 int output = 0;
 GRBgetintparam( from , GRB_INT_PAR_OUTPUTFLAG , & output );
 GRBsetintparam( to , GRB_INT_PAR_OUTPUTFLAG , 0 );
 const int np = GRBgetnumparams( from );
 for( int i = 0 ; i < np ; ++i ) {
  char * name = nullptr;
  if( GRBgetparamname( from , i , & name ) || ( ! name ) ||
      ( ! std::strcmp( name , GRB_INT_PAR_OUTPUTFLAG ) ) )
   continue;
  switch( GRBgetparamtype( from , name ) ) {
   case 1: {
    int vf , vt;
    if( ( ! GRBgetintparam( from , name , & vf ) ) &&
        ( ! GRBgetintparam( to , name , & vt ) ) && ( vf != vt ) )
     GRBsetintparam( to , name , vf );
    break;
    }
   case 2: {
    double vf , vt;
    if( ( ! GRBgetdblparam( from , name , & vf ) ) &&
        ( ! GRBgetdblparam( to , name , & vt ) ) && ( vf != vt ) )
     GRBsetdblparam( to , name , vf );
    break;
    }
   case 3: {
    char vf[ GRB_MAX_STRLEN ] , vt[ GRB_MAX_STRLEN ];
    if( ( ! GRBgetstrparam( from , name , vf ) ) &&
        ( ! GRBgetstrparam( to , name , vt ) ) && std::strcmp( vf , vt ) )
     GRBsetstrparam( to , name , vf );
    break;
    }
   default: ;
   }
  }
 GRBsetintparam( to , GRB_INT_PAR_OUTPUTFLAG , output );

 // the copy is named after the model with "_copy" appended
 char * mname = nullptr;
 if( ! GRBgetstrattr( model , GRB_STR_ATTR_MODELNAME , & mname ) && mname )
  GRBsetstrattr( copy , GRB_STR_ATTR_MODELNAME , mname );

 if( f_callback_set )
  GRBsetcallbackfunc( copy , & GRBMILPSolver_callback , this );

 GRBupdatemodel( copy );
 GRBfreemodel( model );
 model = copy;

 release_env( env );
 env = f_shared_env;
 ++f_env_users[ env ];
 return( true );

 }  // end( GRBMILPSolver::move_to_new_env )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::optimize_model( long & iter )
{
 // the TimeLimit of the model is dblMaxTime, the limit of the whole
 // compute(): each solve is given what is left of it [see
 // MILPSolver::time_left()], and the model gets its own back after (in the
 // environment where the solve has left it)
 double own = GRB_INFINITY;
 GRBgetdblparam( GRBgetenv( updated_model() ) , GRB_DBL_PAR_TIMELIMIT ,
                 & own );
 const double limit = ( own < GRB_INFINITY ) ? time_left( own ) : own;
 if( limit < own )
  GRBsetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_TIMELIMIT , limit );
 const auto done = [ & ]( int status ) {
  if( limit < own )
   GRBsetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_TIMELIMIT , own );
  return( status );
  };

 const auto start = std::chrono::steady_clock::now();
 int status = timed( ePhaseSolve , [ & ] {
  return( optimize( model , iter ) ); } );
 if( ! is_license_refusal( status ) )
  return( done( status ) );

 // the time the first solve has left, within which the new environment is
 // started and the model optimized once more (under a TimeLimit lowered to
 // it, the one of the model being restored after)
 const std::chrono::duration< double > elapsed =
  std::chrono::steady_clock::now() - start;
 const double left = limit - elapsed.count();
 if( ( left <= 0 ) || ( ! move_to_new_env( left ) ) )
  return( done( status ) );

 std::cerr << "GRBMILPSolver::compute: warning: the license service "
              "kept refusing the session [GUROBI error " << status
           << "], the model has been moved to a new one" << std::endl;
 const std::chrono::duration< double > moved =
  std::chrono::steady_clock::now() - start;
 const double rest = limit - moved.count();
 if( rest <= 0 )
  return( done( status ) );
 const bool lowered = rest < own;
 if( lowered )
  GRBsetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_TIMELIMIT , rest );
 status = timed( ePhaseSolve , [ & ] { return( optimize( model , iter ) ); } );
 if( lowered )
  GRBsetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_TIMELIMIT , own );

 return( status );

 }  // end( GRBMILPSolver::optimize_model )

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

GRBMILPSolver::GRBMILPSolver( void ) :
 MILPRelaxationSolver() , env( nullptr ) , model( nullptr ) ,
 f_callback_set( false ) ,
 last_static_rng_con( -1 ) ,
 UpCutOff( Inf< double >() ) , LwCutOff( - Inf< double >() )
{
 // the environment is one for the whole process: see the comment on env in
 // the header for why, and f_env_users for how long it lives
 std::lock_guard< std::mutex > lock( f_env_mutex );

 if( ! f_shared_env ) {
  // the library of Gurobi, where it is opened and not linked
  if( std::string error ; ! GRBMILPSolverAPI::load( error ) )
   throw( std::runtime_error( "GRBMILPSolver::GRBMILPSolver: " + error ) );

  int status = 0;
  f_shared_env = start_env( status );
  if( ! f_shared_env )
   throw( std::runtime_error(
              "GRBMILPSolver::GRBMILPSolver: "
              "starting the environment returned with status " +
              std::to_string( status ) ) );
  }

 env = f_shared_env;
 ++f_env_users[ env ];
 }

/*--------------------------------------------------------------------------*/

GRBMILPSolver::~GRBMILPSolver()
{
 for( auto el : v_ConfigDB )
  delete el;

 if( model )
  GRBfreemodel( model );

 // an environment goes when the last of its users goes
 std::lock_guard< std::mutex > lock( f_env_mutex );
 release_env( env );
 env = nullptr;

 // Free auxiliary structures

 // QP
 grb_qcon.clear();
 grb_qrows.clear();
 grb_qranged.clear();
 grb_nqcon = 0;

 // Ranged constraints
 map_rng_con_aux_var.clear();
 f_aux_valid = false;
 }

 /*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void GRBMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( 0 );

 if( model ) {
  GRBfreemodel( model );
  model = nullptr;
  }

 f_del_shift.clear();  // the deletions pending go with the model
 f_kept = KeptSolution();
 f_vbasis.clear();
 f_cbasis.clear();
 f_basis_excess = 0;
 f_basis_given = f_basis_lost = f_q_changed = false;
 }

 /*--------------------------------------------------------------------------*/

void GRBMILPSolver::apply_env_parameters( void )
{
 if( ! model )
  return;

 auto menv = GRBgetenv( model );

 GRBsetintparam( menv , GRB_INT_PAR_LOGTOCONSOLE , 0 );  // suppress the log

 for( const auto & el : f_int_pars )
  GRBsetintparam( menv , el.first.c_str() , el.second );

 for( const auto & el : f_dbl_pars )
  GRBsetdblparam( menv , el.first.c_str() , el.second );

 for( const auto & el : f_str_pars )
  GRBsetstrparam( menv , el.first.c_str() , el.second.c_str() );

 }  // end( GRBMILPSolver::apply_env_parameters )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::get_obj_coefficients( std::vector< int > & idxs ,
                                          std::vector< double > & vals ) const
{
 vals.resize( idxs.size() );
 if( idxs.empty() )
  return;

 // the coefficients written since the last update, those of the columns
 // added since included, come from f_pending_obj; only the others are read
 // from the model, which has them as of the last update; both are by
 // GUROBI column before the update [see grb_col()]
 std::vector< int > ridx;
 std::vector< std::size_t > rpos;
 for( std::size_t i = 0 ; i < idxs.size() ; ++i ) {
  const int g = grb_col( idxs[ i ] );
  if( auto it = f_pending_obj.find( g ) ; it != f_pending_obj.end() )
   vals[ i ] = it->second;
  else {
   ridx.push_back( g );
   rpos.push_back( i );
   }
  }

 if( ridx.empty() )
  return;

 std::vector< double > rval( ridx.size() );
 GRBgetdblattrlist( model , GRB_DBL_ATTR_OBJ , int( ridx.size() ) ,
                    ridx.data() , rval.data() );
 for( std::size_t k = 0 ; k < ridx.size() ; ++k )
  vals[ rpos[ k ] ] = rval[ k ];

 }  // end( GRBMILPSolver::get_obj_coefficients )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_obj_coefficients( int n , const int * idxs ,
                                          const double * vals )
{
 if( n <= 0 )
  return;

 // only the coefficients that change are written, so that rewriting the
 // linear objective as it is costs no update of the model
 std::vector< int > cidx( idxs , idxs + n );
 std::vector< double > old;
 get_obj_coefficients( cidx , old );
 std::vector< double > cval;
 cval.reserve( n );
 int k = 0;
 for( int i = 0 ; i < n ; ++i )
  if( vals[ i ] != old[ i ] ) {
   cidx[ k++ ] = idxs[ i ];
   cval.push_back( vals[ i ] );
   }
 if( ! k )
  return;
 cidx.resize( k );

 // the GUROBI columns [see grb_col()]
 grb_cols( k , cidx.data() );

 if( int status = GRBsetdblattrlist( model , GRB_DBL_ATTR_OBJ , k ,
                                     cidx.data() , cval.data() ) )
  throw( std::runtime_error( "GRBMILPSolver::set_obj_coefficients: "
                             "GRBsetdblattrlist returned with status " +
                             std::to_string( status ) ) );

 for( int i = 0 ; i < k ; ++i )
  f_pending_obj[ cidx[ i ] ] = cval[ i ];
 f_model_dirty = true;

 }  // end( GRBMILPSolver::set_obj_coefficients )

/*--------------------------------------------------------------------------*/

GRBmodel * GRBMILPSolver::updated_model( void ) const
{
 if( f_model_dirty ) {
  update_now();
  // a changed model has no solution, the kept one included, and no
  // certificate to come [see ensure_certificate()]
  f_kept.valid = false;
  f_cert_status = 0;
  }

 return( model );

 }  // end( GRBMILPSolver::updated_model )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::update_now( void ) const
{
 const int status = GRBupdatemodel( model );
 f_model_dirty = false;
 f_pending_obj.clear();
 f_del_shift.clear();
 f_new_cols = f_new_rows = 0;
 return( status );

 }  // end( GRBMILPSolver::update_now )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::sync_additions( void )
{
 if( f_new_cols || f_new_rows )
  update_now();

 }  // end( GRBMILPSolver::sync_additions )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::num_cols( void ) const
{
 int nv = 0;
 GRBgetintattr( model , GRB_INT_ATTR_NUMVARS , & nv );
 return( nv + f_new_cols - int( f_del_shift.size() ) );

 }  // end( GRBMILPSolver::num_cols )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::new_col( void )
{
 // the deletions still pending are made effective first: GUROBI given
 // deleted and added columns in one update loses the basis, and the next
 // solve starts from scratch
 if( ! f_del_shift.empty() )
  update_now();

 // GUROBI numbers the new column after all those it has before the update,
 // the deleted ones included
 int nv = 0;
 GRBgetintattr( model , GRB_INT_ATTR_NUMVARS , & nv );
 const int g = nv + f_new_cols;
 ++f_new_cols;
 f_pending_obj[ g ] = 0;
 f_model_dirty = true;
 return( g - int( f_del_shift.size() ) );

 }  // end( GRBMILPSolver::new_col )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::grb_col( int j ) const
{
 if( f_del_shift.empty() || ( j == Inf< int >() ) )
  return( j );

 // with d_0 < d_1 < ... the deleted columns, the column j of the model
 // after the update is j + k before it, k being the number of i such that
 // d_i - i <= j, as d_i - i is nondecreasing [see f_del_shift]
 return( j + int( std::upper_bound( f_del_shift.begin() ,
                                    f_del_shift.end() , j ) -
                  f_del_shift.begin() ) );

 }  // end( GRBMILPSolver::grb_col )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::grb_cols( int n , int * j ) const
{
 if( f_del_shift.empty() )
  return;

 for( int i = 0 ; i < n ; ++i )
  j[ i ] = grb_col( j[ i ] );

 }  // end( GRBMILPSolver::grb_cols )

/*--------------------------------------------------------------------------*/

char GRBMILPSolver::grb_sense( char s )
{
 return( ( s == 'L' ) ? GRB_LESS_EQUAL : ( s == 'G' ) ? GRB_GREATER_EQUAL :
         ( s == 'E' ) ? GRB_EQUAL : s );

 }  // end( GRBMILPSolver::grb_sense )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::sol_int_attr( const char * name , int * value ) const
{
 auto m = updated_model();
 if( ! f_kept.valid )
  return( GRBgetintattr( m , name , value ) );

 if( ! std::strcmp( name , GRB_INT_ATTR_STATUS ) )
  *value = f_kept.status;
 else
  if( ! std::strcmp( name , GRB_INT_ATTR_SOLCOUNT ) )
   *value = f_kept.solcount;
  else
   return( GRB_ERROR_DATA_NOT_AVAILABLE );

 return( 0 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int GRBMILPSolver::sol_dbl_attr( const char * name , double * value ) const
{
 auto m = updated_model();
 if( ! f_kept.valid )
  return( GRBgetdblattr( m , name , value ) );

 if( ! std::strcmp( name , GRB_DBL_ATTR_OBJVAL ) ) {
  if( std::isnan( f_kept.objval ) )
   return( GRB_ERROR_DATA_NOT_AVAILABLE );
  *value = f_kept.objval;
  }
 else
  if( ! std::strcmp( name , GRB_DBL_ATTR_OBJBOUND ) ) {
   if( f_kept.objbound_err )
    return( f_kept.objbound_err );
   *value = f_kept.objbound;
   }
  else
   if( ! std::strcmp( name , GRB_DBL_ATTR_RUNTIME ) )
    *value = f_kept.runtime;
   else
    if( ! std::strcmp( name , GRB_DBL_ATTR_NODECOUNT ) )
     *value = f_kept.nodecount;
    else
     return( GRB_ERROR_DATA_NOT_AVAILABLE );

 return( 0 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int GRBMILPSolver::sol_dbl_attrarray( const char * name , int first ,
                                      int len , double * values ) const
{
 auto m = updated_model();
 if( ! f_kept.valid )
  return( GRBgetdblattrarray( m , name , first , len , values ) );

 const std::vector< double > * v = nullptr;
 if( ! std::strcmp( name , GRB_DBL_ATTR_X ) )
  v = & f_kept.x;
 else
  if( ! std::strcmp( name , GRB_DBL_ATTR_RC ) )
   v = & f_kept.rc;
  else
   if( ! std::strcmp( name , GRB_DBL_ATTR_PI ) )
    v = & f_kept.pi;

 if( ( ! v ) || ( first < 0 ) || ( len < 0 ) ||
     ( std::size_t( first ) + std::size_t( len ) > v->size() ) )
  return( GRB_ERROR_DATA_NOT_AVAILABLE );

 std::copy_n( v->begin() + first , len , values );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::free_workspace( void )
{
 auto m = updated_model();
 int n , r;
 if( GRBgetintattr( m , GRB_INT_ATTR_NUMVARS , & n ) ||
     GRBgetintattr( m , GRB_INT_ATTR_NUMCONSTRS , & r ) )
  return;

 KeptSolution kept;
 kept.x.resize( n );
 kept.rc.resize( n );
 kept.pi.resize( r );
 if( GRBgetintattr( m , GRB_INT_ATTR_STATUS , & kept.status ) ||
     GRBgetintattr( m , GRB_INT_ATTR_SOLCOUNT , & kept.solcount ) ||
     GRBgetdblattr( m , GRB_DBL_ATTR_RUNTIME , & kept.runtime ) )
  return;

 // a dual simplex stopped by the cutoff has the duals and no primal
 // solution: what GUROBI does not have is kept as missing, NaN for the
 // value and an empty vector, and is answered as GUROBI would answer
 if( GRBgetdblattr( m , GRB_DBL_ATTR_OBJVAL , & kept.objval ) )
  kept.objval = std::numeric_limits< double >::quiet_NaN();
 if( GRBgetdblattrarray( m , GRB_DBL_ATTR_X , 0 , n , kept.x.data() ) )
  kept.x.clear();
 if( GRBgetdblattrarray( m , GRB_DBL_ATTR_RC , 0 , n , kept.rc.data() ) )
  kept.rc.clear();
 if( r && GRBgetdblattrarray( m , GRB_DBL_ATTR_PI , 0 , r ,
                              kept.pi.data() ) )
  kept.pi.clear();
 if( kept.x.empty() && kept.pi.empty() && ( n || r ) )
  return;  // a solve with nothing to keep is left in the model

 kept.objbound_err = GRBgetdblattr( m , GRB_DBL_ATTR_OBJBOUND ,
                                    & kept.objbound );
 if( GRBgetdblattr( m , GRB_DBL_ATTR_NODECOUNT , & kept.nodecount ) )
  kept.nodecount = 0;

 // the basis, which a solve that ends without one (say, a barrier without
 // crossover) does not have: the next solve then starts cold
 std::vector< int > vb( n ) , cb( r );
 if( GRBgetintattrarray( m , GRB_INT_ATTR_VBASIS , 0 , n , vb.data() ) ||
     ( r && GRBgetintattrarray( m , GRB_INT_ATTR_CBASIS , 0 , r ,
                                cb.data() ) ) ) {
  vb.clear();
  cb.clear();
  }

 auto copy = GRBcopymodel( m );
 if( ! copy )
  return;

 // the copy is named after the model with "_copy" appended: it gets the
 // name of the model, which is what a written model says
 char * name = nullptr;
 if( ! GRBgetstrattr( m , GRB_STR_ATTR_MODELNAME , & name ) && name ) {
  GRBsetstrattr( copy , GRB_STR_ATTR_MODELNAME , name );
  GRBupdatemodel( copy );
  }

 GRBfreemodel( model );
 model = copy;
 apply_env_parameters();

 f_kept = std::move( kept );
 f_kept.valid = true;
 f_vbasis = std::move( vb );
 f_cbasis = std::move( cb );
 f_basis_excess = 0;
 f_basis_lost = true;  // the copy has no basis

 }  // end( GRBMILPSolver::free_workspace )

/*--------------------------------------------------------------------------*/

State * GRBMILPSolver::get_State( void ) const
{
 if( f_vbasis.empty() )
  return( MILPSolver::get_State() );

 auto st = new MILPSolverState();
 st->solver = classname();
 st->col_stat = f_vbasis;
 st->row_stat = f_cbasis;
 get_col_bounds( *st );
 return( st );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::put_State( const State & state )
{
 auto st = dynamic_cast< const MILPSolverState * >( & state );
 if( ( ! st ) || ( st->solver != classname() ) )
  return;

 put_col_bounds( *st );
 if( st->col_stat.empty() )
  return;

 f_vbasis = st->col_stat;
 f_cbasis = st->row_stat;
 f_basis_excess = 0;
 f_basis_given = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::put_State( State && state )
{
 auto st = dynamic_cast< MILPSolverState * >( & state );
 if( ( ! st ) || ( st->solver != classname() ) )
  return;

 put_col_bounds( *st );
 if( st->col_stat.empty() )
  return;

 f_vbasis = std::move( st->col_stat );
 f_cbasis = std::move( st->row_stat );
 f_basis_excess = 0;
 f_basis_given = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::restore_basis( void )
{
 const bool give = f_basis_given || f_basis_lost || f_q_changed;
 f_basis_given = f_basis_lost = f_q_changed = false;

 if( f_vbasis.empty() )
  return;

 auto vb = std::move( f_vbasis );
 auto cb = std::move( f_cbasis );
 f_vbasis.clear();
 f_cbasis.clear();
 int excess = f_basis_excess;
 f_basis_excess = 0;

 if( ! give )  // GUROBI starts from its own state
  return;

 auto m = updated_model();
 int n , r;
 if( GRBgetintattr( m , GRB_INT_ATTR_NUMVARS , & n ) ||
     GRBgetintattr( m , GRB_INT_ATTR_NUMCONSTRS , & r ) ||
     ( std::size_t( n ) < vb.size() ) || ( std::size_t( r ) < cb.size() ) )
  return;

 // the columns added since are nonbasic at a finite bound, or superbasic
 // if they have none, and the rows added since are basic [see basis_del()]
 const int n0 = int( vb.size() );
 vb.resize( n , GRB_NONBASIC_LOWER );
 if( n > n0 ) {
  std::vector< double > l( n - n0 ) , u( n - n0 );
  if( ( ! GRBgetdblattrarray( m , GRB_DBL_ATTR_LB , n0 , n - n0 ,
                              l.data() ) ) &&
      ( ! GRBgetdblattrarray( m , GRB_DBL_ATTR_UB , n0 , n - n0 ,
                              u.data() ) ) )
   for( int k = 0 ; k < n - n0 ; ++k )
    if( l[ k ] <= -GRB_INFINITY )
     vb[ n0 + k ] = ( u[ k ] >= GRB_INFINITY ) ? GRB_SUPERBASIC
                                               : GRB_NONBASIC_UPPER;
  }
 cb.resize( r , GRB_BASIC );

 // a deleted row whose slack was nonbasic, or a deleted column that was
 // basic, leaves a number of basic statuses other than that of the basis
 // kept: the slacks of the last rows make it up, and if it cannot be made
 // up, GUROBI starts from its own state
 for( int i = r ; excess && ( i-- > 0 ) ; )
  if( ( excess > 0 ) == ( cb[ i ] == GRB_BASIC ) ) {
   cb[ i ] = ( excess > 0 ) ? GRB_NONBASIC_LOWER : GRB_BASIC;
   excess += ( excess > 0 ) ? -1 : 1;
   }
 if( excess )
  return;

 GRBsetintattrarray( m , GRB_INT_ATTR_VBASIS , 0 , n , vb.data() );
 if( r )
  GRBsetintattrarray( m , GRB_INT_ATTR_CBASIS , 0 , r , cb.data() );

 }  // end( GRBMILPSolver::restore_basis )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::basis_del( const std::vector< int > & del , bool rows )
{
 if( f_vbasis.empty() && f_cbasis.empty() )  // no basis is kept
  return;

 // one pass, del being sorted; an index beyond the basis is that of a row
 // or a column added since, which the basis does not have yet
 auto & stat = rows ? f_cbasis : f_vbasis;
 std::size_t w = 0;
 for( std::size_t i = 0 , d = 0 ; i < stat.size() ; ++i )
  if( ( d < del.size() ) && ( int( i ) == del[ d ] ) ) {
   ++d;
   if( rows ? ( stat[ i ] != GRB_BASIC ) : ( stat[ i ] == GRB_BASIC ) )
    f_basis_excess += rows ? 1 : -1;
   }
  else
   stat[ w++ ] = stat[ i ];
 stat.resize( w );

 }  // end( GRBMILPSolver::basis_del )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::add_qp_term( int i , int j , double delta )
{
 if( delta == 0 )
  return;

 GRBaddqpterms( model , 1 , & i , & j , & delta );
 f_q_changed = true;

 }  // end( GRBMILPSolver::add_qp_term )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::add_qp_terms( std::vector< int > & i ,
                                  std::vector< int > & j ,
                                  std::vector< double > & delta )
{
 std::size_t k = 0;
 for( std::size_t h = 0 ; h < delta.size() ; ++h )
  if( delta[ h ] != 0 ) {
   i[ k ] = grb_col( i[ h ] );
   j[ k ] = grb_col( j[ h ] );
   delta[ k++ ] = delta[ h ];
   }
 if( ! k )
  return;

 GRBaddqpterms( model , int( k ) , i.data() , j.data() , delta.data() );
 f_q_changed = true;

 }  // end( GRBMILPSolver::add_qp_terms )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::load_problem( void )
{
 MILPSolver::load_problem();

 int status = 0;

 grb_qcon.clear();
 grb_qrows.clear();
 grb_qranged.clear();
 grb_nqcon = 0;

 map_rng_con_aux_var.clear();
 f_aux_valid = false;

 if( model ) {
  GRBfreemodel( model );
  model = nullptr;
 }

 std::vector< double > grb_lb = lb;
 std::vector< double > grb_ub = ub;
 std::vector< double > grb_rhs = rhs;

 for( int i = 0 ; i < numcols ; ++i ) {
  if( grb_lb[ i ] == -Inf< double >() )
   grb_lb[ i ] = -GRB_INFINITY;
  if( grb_ub[ i ] == Inf< double >() )
   grb_ub[ i ] = GRB_INFINITY;
  }

 for( int i = 0 ; i < numrows ; ++i ) {
  if( grb_rhs[ i ] == -Inf< double >() )
   grb_rhs[ i ] = -GRB_INFINITY;
  else
   if( grb_rhs[ i ] == Inf< double >() )
    grb_rhs[ i ] = GRB_INFINITY;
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

 // a linear row free on both sides (a relaxed one too [see MILPSolver])
 // would be a'x <= GRB_INFINITY, on which a warm re-solve after a change of
 // the coefficients ends in numerical trouble: it is rather the ranged row
 // a'x + s = 0 with a free slack s [see make_free_row()], which keeps the
 // index of the row and binds nothing
 std::vector< char > row_sense( sense );
 std::vector< double > grb_rngval( rngval );
 // free_rows has the indices of the linear rows of GUROBI, which skip the
 // quadratic rows, each a quadratic constraint with its linear part, as
 // the map of the slacks has [see map_rng_con_aux_var, grb_add_qrow()]
 std::vector< int > free_rows;
 for( int i = 0 , nolin = 0 ; i < numrows ; ++i ) {
  if( is_qcp && ( ! q_part[ i ].empty() ) ) {
   ++nolin;
   continue;
   }
  if( is_free_row( sense[ i ] , rhs[ i ] ) ) {
   row_sense[ i ] = 'R';
   grb_rhs[ i ] = 0;
   grb_rngval[ i ] = 0;
   free_rows.push_back( i - nolin );
   }
  }

 // creating model with only variables inside; the model copies the
 // environment, which is shared with the Solver of the other threads, and
 // an environment is not to be used by two threads together
 {
  std::lock_guard< std::mutex > lock( f_env_mutex );
  status = GRBnewmodel( env , & model , prob_name.c_str() , numcols ,
			objective.data() , grb_lb.data() , grb_ub.data() ,
			xctype.data() ,
			use_custom_names ? colname.data() : nullptr );
  }

 // the environment being shared, what this Solver was told is given to the
 // environment of its own model [see apply_env_parameters()]
 apply_env_parameters();

 // setting model sense
 GRBsetintattr( model , GRB_INT_ATTR_MODELSENSE , objsense);

 if( is_sqp || is_qp ) {
  // Now we just add the diagonal elements of the quadratic matrix, the
  // nonzero ones with their indices
  std::vector< double > double_q_obj;
  std::vector< int > qp_indices;
  for( int i = 0 ; i < numcols ; ++i )
   if( q_objective[ i ] != 0 ) {
    double_q_obj.push_back( q_objective[ i ] );
    qp_indices.push_back( i );
    }
  int n_qp = qp_indices.size();

  // adding q_objective information automatically changes the problem type
  // from linear to quadratic
  GRBaddqpterms( model , n_qp , qp_indices.data() , qp_indices.data() ,
                 double_q_obj.data() );

  // Now check if we also have some off diagonal elements
  if( numnnzq != 0 ) {
    /* We have a non-separable Quadratic Problem. MILPSolver data are
    * already stored in the format required by Gurobi. */
    GRBaddqpterms( model , numnnzq , ndq_rowind.data() , ndq_colind.data() ,
                   ndq_objective.data() );
  }
 }

 // Now we can add all the constraints
 if( ! is_qcp ) {
  // LP configuration. In MILPSolver the coefficient matrix is stored by
  // columns. IN Gurobi we need to transpose it by rows

  std::vector< int > n_nz_row( numrows , 0 );
  // retrieving number of nonzeros in each row
  for( size_t i = 0 ; i < matind.size() ; ++i ) {
    int row = matind[ i ];
    ++n_nz_row[ row ];
  }

  // constructing the transposed matrix and transforming sense in grb_sense
  std::vector< double > matval_t( matval.size() , 0.0 );
  std::vector< int > matind_t( matind.size() , 0);
  std::vector< int > matbeg_t( numrows , 0 );
  std::vector< char > grb_sense( numrows , 'R' );
  // filling matbeg_t
  for( int j = 0 ; j < numrows ; ++j ) {
    switch( row_sense[ j ] ) {
      case( 'L' ): grb_sense[ j ] = GRB_LESS_EQUAL;
              break;
      case( 'E' ): grb_sense[ j ] = GRB_EQUAL;
              break;
      case( 'G' ): grb_sense[ j ] = GRB_GREATER_EQUAL;
              break;
      }
    if( j > 0 )
      matbeg_t[ j ] = matbeg_t[ j - 1 ] + n_nz_row[ j - 1 ];
 }

  int z = 0;
  std::vector< int > inserted_el_row( numrows , 0 );
  // filling matind_t and matval_t
  for( int i = 0 ; i < matind.size() ; ++i ) {
    int row = matind[ i ];
    // we stepped to the next column
    while( ( z != numcols - 1 ) && ( i == matbeg[ z + 1 ] ) )
      ++z;
    // where we have to insert the new value
    int pos = matbeg_t[ row ] + inserted_el_row[ row ];
    ++inserted_el_row[ row ];
    matval_t[ pos ] = matval[ i ];
    matind_t[ pos ] = z;
  }
  
  // adding constraints (grouping non-ranged and singularly ranged)
  int n_ranged_con = 0;
  for( int j = 0 ; j < numrows ; ) {

    int tmp = j;
    int tot_nnz = 0;
    int n_constrs = 0; // number of non-ranged constraints in group
    while( grb_sense[ j ] != 'R' ) {
      ++n_constrs;
      tot_nnz = tot_nnz + n_nz_row[ j ];
      ++j;
      if( j == numrows )
        break;
    }

    if( row_sense[ tmp ] != 'R' ) { // not ranged case

      // the rows of the group start at matbeg_t[ tmp ] in matind_t and
      // matval_t, and GRBaddconstrs() wants their beginnings from there
      std::vector< int > matbeg_group_con( n_constrs , 0 );
      for( int i = 0 ; i < n_constrs ; ++i )
        matbeg_group_con[ i ] = matbeg_t[ tmp + i ] - matbeg_t[ tmp ];

      int error = GRBaddconstrs( model , n_constrs , tot_nnz ,
                    matbeg_group_con.data() ,
                    matind_t.data() + matbeg_t[ tmp ] ,
                    matval_t.data() + matbeg_t[ tmp ] , & grb_sense[ tmp ] ,
                    & grb_rhs[ tmp ] ,
                    use_custom_names ? & rowname[ tmp ] : nullptr );

      if( error ) {
        // Some error was thrown while adding the constraint
        std::string msg = std::string("GRBMILPSolver Error [")
          + __func__ + "]: GRBaddconstrs returned status "
          + std::to_string( error ) + ". \n";

        // Print warning message in Gurobi log
        GRBmsg( GRBgetenv(model), msg.c_str() );

        // Print warning message in MILPSolver DEBUG
        DEBUG_LOG( msg.c_str() );
        }
      }
    else { // ranged case
      // retrieve constraint name
      char * name = use_custom_names ? rowname[ j ] : NULL;
      
      // Filling map between ranged constraint and auxiliary variables built
      // by Gurobi
      // See GRBMILPSolver.h for further information
      map_rng_con_aux_var.push_back( { j , numcols + n_ranged_con } );
      f_aux_valid = false;

      if( j < static_cons)
        last_static_rng_con = n_ranged_con;

      if( grb_rngval[ j ] > 0 )
        GRBaddrangeconstr( model , n_nz_row[ j ] ,
                          & matind_t[ matbeg_t[ j ] ] ,
                          & matval_t[ matbeg_t[ j ] ] , grb_rhs[ j ] ,
                          grb_rhs[ j ] + grb_rngval[ j ] ,
                          name );
      else
        GRBaddrangeconstr( model , n_nz_row[ j ] ,
                          & matind_t[ matbeg_t[ j ] ] ,
                          & matval_t[ matbeg_t[ j ] ] ,
                          grb_rhs[ j ] + grb_rngval[ j ] , grb_rhs[ j ] ,
                          name );
      ++n_ranged_con;
      ++j;
    }
  }
 }
 else{
  // with quadratic rows the model is built one row at a time: a linear
  // row as such, a quadratic one as a quadratic constraint of GUROBI, with
  // its linear part [see grb_add_qrow()]
  grb_qcon.assign( numrows , -1 );
  int n_ranged_con = 0;
  int nlin = 0;  // the linear rows of GUROBI so far
  std::vector< int > ranged_idxs;  // the linear rows that are ranged
  std::vector< int > lind;
  std::vector< double > lval;

  for( int i = 0 ; i < numrows ; ++i ) {
   char * name = use_custom_names ? rowname[ i ] : nullptr;

   // the matrix is by rows when there are quadratic rows
   lind.assign( matind.begin() + matbeg[ i ] ,
                matind.begin() + matbeg[ i ] + matcnt[ i ] );
   lval.assign( matval.begin() + matbeg[ i ] ,
                matval.begin() + matbeg[ i ] + matcnt[ i ] );

   if( ! q_part[ i ].empty() ) {
    grb_add_qrow( i , lind , lval , q_part[ i ] , sense[ i ] , grb_rhs[ i ] ,
                  rngval[ i ] , name );
    continue;
    }

   if( row_sense[ i ] != 'R' )
    GRBaddconstr( model , int( lind.size() ) , lind.data() , lval.data() ,
                  grb_sense( row_sense[ i ] ) , grb_rhs[ i ] , name );
   else {
    ranged_idxs.push_back( nlin );
    if( i < static_cons )
     last_static_rng_con = n_ranged_con;
    const double lo = grb_rhs[ i ] + std::min( grb_rngval[ i ] , 0.0 );
    GRBaddrangeconstr( model , int( lind.size() ) , lind.data() ,
                       lval.data() , lo , lo + std::abs( grb_rngval[ i ] ) ,
                       name );
    ++n_ranged_con;
    }
   ++nlin;
   }

  // the slacks of the ranged rows, which GUROBI makes at the update after
  // all the columns [see map_rng_con_aux_var]
  for( int k = 0 ; k < n_ranged_con ; ++k )
   map_rng_con_aux_var.push_back( { ranged_idxs[ k ] , numcols + k } );
  f_aux_valid = false;
  }

 status = update_now();
 if( status != 0 )
  throw( std::runtime_error(
             "GRBMILPSolver::load_problem: "
             "GRBupdatemodel returned with status " +
             std::to_string( status ) ) );

 // the slacks of the free rows, which exist only now, are freed; both the
 // rows and the map are in increasing order of the row
 auto it_free = map_rng_con_aux_var.begin();
 for( auto i : free_rows ) {
  while( it_free->first != i )
   ++it_free;
  GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , it_free->second ,
                        -GRB_INFINITY );
  GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , it_free->second ,
                        GRB_INFINITY );
  f_model_dirty = true;
  }

 // the base representation isn't needed anymore
 MILPSolver::clear_problem( 15 );

 }  // end( GRBMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

double GRBMILPSolver::get_problem_lb( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_lb( var );
 if( b == -Inf< double >() )
  b = -GRB_INFINITY;

 return( b );
 }

/*--------------------------------------------------------------------------*/

double GRBMILPSolver::get_problem_ub( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_ub( var );
 if( b == Inf< double >() )
  b = GRB_INFINITY;

 return( b );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > GRBMILPSolver::get_problem_bounds(
					      const ColVariable & var ) const
{
 auto ret = MILPSolver::get_problem_bounds( var );
 if( ret[ 0 ] == -Inf< double >() )
  ret[ 0 ] = -GRB_INFINITY;
 if( ret[ 1 ] == Inf< double >() )
  ret[ 1 ] = GRB_INFINITY;

 return( ret );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::guts_of_compute( void )
{
 // Note: locking, process_modifications() and the LP cut separation loop
 // (when intRelaxIntVars == 2) are all handled by MILPSolver::compute().
 // This method is only responsible for the actual Gurobi call.

 // if required, write the problem to file- - - - - - - - - - - - - - - - - -
 if( ! output_file.empty() ) {
  GRBwrite( updated_model() , output_file.c_str() );
 }

 // the solution kept from the previous solve is about to be replaced, and
 // so is the status that awaited its certificate
 f_kept.valid = false;
 f_cert.ready = false;
 f_cert_answer = 0;  // the results are those of GUROBI
 f_cert_status = 0;
 f_lowprec_dual = f_lowprec_gap = std::numeric_limits< double >::quiet_NaN();

 // figure out which API function is to be called - - - - - - - - - - - - - -
 bool is_qp = false;
 int qp;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_IS_QP , &qp );

 int qcp;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_IS_QCP , &qcp );

 if( qp == 1 ) {
  DEBUG_LOG( "GUROBI problem type: QP" << std::endl );
  is_qp = true;
 }
 else if( qcp == 1 ) {
  DEBUG_LOG( "GUROBI problem type: QCP" << std::endl );
  is_qp = true;
 }
 else{
  DEBUG_LOG( "GUROBI problem type: MIP or LP" << std::endl );
 }

 // a model that the presolve of Gurobi finds infeasible or unbounded
 // (INF_OR_UNBD) is solved again with DualReductions = 0, which tells the
 // two apart, as the documentation of Gurobi says, a MIP as a continuous
 // model: kInfeasible or kUnbounded instead of the guess kUnbounded, which
 // decode_model_status() gives to INF_OR_UNBD; nonzero if that solve fails
 auto settle_inf_or_unbd = [ & ]( int & m_status ) -> int {
  if( m_status != GRB_INF_OR_UNBD )
   return( 0 );
  int saved;
  GRBgetintparam( GRBgetenv( model ) , GRB_INT_PAR_DUALREDUCTIONS , & saved );
  GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_DUALREDUCTIONS , 0 );
  const int status = optimize_model( elapsed_iter );
  if( ! status )
   sol_int_attr( GRB_INT_ATTR_STATUS , & m_status );
  GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_DUALREDUCTIONS , saved );
  return( status );
  };

 // the actual call to GUROBI- - - - - - - - - - - - - - - - - - - - - - - - -

 // dispatch LP vs MIP: the MIP path is taken only if the model has integer
 // columns, i.e., with intRelaxIntVars == 0; with 1 or 2 the integer
 // Variable are loaded as continuous ones, int_vars is 0, and the LP (or
 // QP) path is taken, where no callback is installed; with 2 it is
 // MILPSolver::compute() that runs the cut separation loop around this
 // method
 if( ( int_vars > 0 ) && ( relax_int_vars != 2 ) ) {  // the MIP case- - - - -

  if( ( CutSepPar & 7 ) ||
      ( UpCutOff < Inf< double >() ) || ( LwCutOff > - Inf< double >() ) ) {
   // the callback has to be set
   GRBsetcallbackfunc( model , & GRBMILPSolver_callback , this );

   if( CutSepPar & 3 ) {  // we do user cut separation.
    // Simply shut off a few presolve reductions that can sometimes prevent
    // the cut from being applied to the presolved model.
    GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_PRECRUSH , 1 );
   }

   if( CutSepPar & 4 )  // we do lazy constraint separation.
    // We have to set the possibility in Gurobi.
    GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_LAZYCONSTRAINTS , 1 );

   f_callback_set = true;
   }
  else {
   if( f_callback_set ) {    // the callback was set
    GRBsetcallbackfunc( model , NULL , nullptr );  // un-set it
    f_callback_set = false;
    }
  }

  int opt_status = optimize_model( elapsed_iter );

  // an exception of the callback, kept there, is thrown again here
  if( f_cb_failed.exchange( false ) )
   std::rethrow_exception( std::exchange( f_cb_exception , nullptr ) );

  if( int status = opt_status ) { //error

   sol_status = decode_grb_error( status );
   return( sol_status );
   }

  int m_status;
  sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );
  if( int status = settle_inf_or_unbd( m_status ) ) {
   sol_status = decode_grb_error( status );
   return( sol_status );
   }

  // a run that the callback interrupted at a cutoff is no failure, and
  // MILPSolver::compute() gives kCutOff for it
  if( ( m_status == GRB_INTERRUPTED ) && f_cutoff_stop )
   sol_status = kError;
  else
   sol_status = decode_model_status( m_status );
  return( sol_status );
  }

 // the continuous case - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // (no MIP callback is installed here even if CutSepPar > 0: when
 // relax_int_vars == 2 the LP separation loop is driven by MILPSolver
 // around this method)

 if( f_callback_set ) {    // a callback was set in a previous solve
  GRBsetcallbackfunc( model , NULL , nullptr );  // un-set it
  f_callback_set = false;
  }

 restore_basis();

 const bool lp_cutoff = set_lp_cutoff();
 int status = optimize_ipm_fallback();
 if( lp_cutoff )
  reset_lp_cutoff();

 if( status ) {
  sol_status = decode_grb_error( status );
  return( sol_status );
  }

 int m_status;
 sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );

 // the dual simplex may call optimal a QP whose solution violates the
 // bounds of the variables far beyond the tolerance (seen on an infeasible
 // one, which the primal simplex and the barrier tell infeasible): such an
 // answer is no solution, and the model is solved again from scratch with
 // the primal simplex; this only for a basic solution, since that of the
 // barrier without crossover has none, and its MaxVio also holds the
 // complementarity violation, which BarConvTol has already accepted. Far
 // beyond is relative to the largest finite bound and right-hand side,
 // since MaxVio is absolute and a model whose data reach 1e+5 has
 // violations of 1e-6 from the round-off alone
 if( m_status == GRB_OPTIMAL ) {
  auto menv = GRBgetenv( model );
  double vio = 0;
  double ftol = 1e-6;
  double mbnd = 0;
  double mrhs = 0;
  int vbasis;
  GRBgetdblattr( model , GRB_DBL_ATTR_MAX_VIO , & vio );
  GRBgetdblparam( menv , GRB_DBL_PAR_FEASIBILITYTOL , & ftol );
  GRBgetdblattr( model , GRB_DBL_ATTR_MAX_BOUND , & mbnd );
  GRBgetdblattr( model , GRB_DBL_ATTR_MAX_RHS , & mrhs );
  const double scale = std::max( { 1.0 , mbnd , mrhs } );
  if( ( vio > std::max( 1e-6 , 1e3 * ftol ) * scale ) &&
      ( ! GRBgetintattrelement( model , GRB_INT_ATTR_VBASIS , 0 ,
                                & vbasis ) ) ) {
   int method;
   GRBgetintparam( menv , GRB_INT_PAR_METHOD , & method );
   GRBsetintparam( menv , GRB_INT_PAR_METHOD , GRB_METHOD_PRIMAL );
   GRBreset( model , 0 );
   const int st = optimize_model( elapsed_iter );
   GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_METHOD , method );
   if( st ) {
    sol_status = decode_grb_error( st );
    return( sol_status );
    }
   sol_int_attr( GRB_INT_ATTR_STATUS , & m_status );
   }
  }

 // a continuous QP that the dual simplex calls infeasible, or infeasible or
 // unbounded, may well have a solution: the proof is a ray of the dual,
 // which the round-off of data that span many orders of magnitude can fake
 // from the basis of the previous solve and from scratch alike, e.g., on the
 // master problem of a bundle method whose subgradients have components
 // from 1e-11 to 1e+2, which the dual simplex of 13.0 calls INF_OR_UNBD
 // after 24787 iterations, infeasible with DualReductions 0 and INF_OR_UNBD
 // again from scratch after as many, while the primal simplex from scratch
 // solves it in 964. Such a QP is solved again from scratch by the primal
 // simplex, whose phase 1 finds a solution if there is one, and which tells an
 // infeasible model from an unbounded one with DualReductions 0 if its
 // presolve cannot; not a QCP, which the simplex does not solve, nor an LP,
 // whose every infeasible solve (e.g., a subproblem of a decomposition that
 // asks for a feasibility cut) would be done twice, nor a MIP, whose solve
 // from scratch is a whole branch-and-bound. Only an answer about the model
 // (optimal, infeasible, unbounded) replaces the first one: whatever else the
 // primal simplex says (e.g., that it stops on numerical troubles or at the
 // time limit), the first answer stays
 int is_mip = 0;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_IS_MIP , & is_mip );
 bool primal_tried = false;
 if( ( qp == 1 ) && ( ! is_mip ) &&
     ( ( m_status == GRB_INFEASIBLE ) || ( m_status == GRB_INF_OR_UNBD ) ) ) {
  primal_tried = true;
  const int first = m_status;
  int method;
  GRBgetintparam( GRBgetenv( model ) , GRB_INT_PAR_METHOD , & method );
  GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_METHOD ,
                  GRB_METHOD_PRIMAL );
  GRBreset( model , 0 );
  int status = optimize_model( elapsed_iter );
  if( ! status ) {
   sol_int_attr( GRB_INT_ATTR_STATUS , & m_status );
   status = settle_inf_or_unbd( m_status );
   }
  GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_METHOD , method );
  if( status ) {
   sol_status = decode_grb_error( status );
   return( sol_status );
   }
  if( ( m_status != GRB_OPTIMAL ) && ( m_status != GRB_INFEASIBLE ) &&
      ( m_status != GRB_UNBOUNDED ) )
   m_status = first;
  }

 // a model that the presolve finds infeasible or unbounded, told apart
 if( int status = settle_inf_or_unbd( m_status ) ) {
  sol_status = decode_grb_error( status );
  return( sol_status );
  }

 // a simplex started from the basis of the previous solve may stop on
 // numerical troubles that a solve from scratch does not meet, e.g., on a
 // master of a cutting-plane method with a few hundred cuts: one more try
 // with no basis. The same holds for a continuous QCP that the barrier
 // calls infeasible (a QP has already been tried by the primal simplex,
 // see above); not for an LP nor for a MIP, as above. Only an optimal
 // solution overturns the first answer: whatever else the solve from
 // scratch says (e.g., that it stops on numerical troubles), the model
 // stays infeasible, as the master problem of a bundle method with t so
 // small that 1 / t is enormous
 if( ( m_status == GRB_NUMERIC ) ||
     ( ( m_status == GRB_INFEASIBLE ) && ( ! is_mip ) && is_qp &&
       ( ! primal_tried ) ) ) {
  const int first = m_status;
  GRBreset( model , 0 );
  if( int status = optimize_model( elapsed_iter ) ) {
   sol_status = decode_grb_error( status );
   return( sol_status );
   }
  sol_int_attr( GRB_INT_ATTR_STATUS , & m_status );
  if( ( first == GRB_INFEASIBLE ) && ( m_status != GRB_OPTIMAL ) )
   m_status = first;
  }

 // a continuous QP whose quadratic coefficients are far larger than its
 // linear ones, e.g., the dual master problem of a bundle method with a
 // large t, may stop on numerical troubles also from scratch, while the
 // same QP with the objective divided by its largest quadratic coefficient
 // is solved: one more try with that ObjScale, which the automatic scaling
 // by the largest linear coefficient (a negative ObjScale) cannot replace,
 // since on such a QP it fails or gives a wrong optimum
 if( ( m_status == GRB_NUMERIC ) && ( ! is_mip ) ) {
  int nqz = 0;
  GRBgetintattr( updated_model() , GRB_INT_ATTR_NUMQNZS , & nqz );
  double qmax = 0;
  if( nqz > 0 ) {
   std::vector< int > qr( nqz ) , qc( nqz );
   std::vector< double > qv( nqz );
   if( ! GRBgetq( updated_model() , & nqz , qr.data() , qc.data() ,
                  qv.data() ) )
    for( int i = 0 ; i < nqz ; ++i )
     qmax = std::max( qmax , std::abs( qv[ i ] ) );
   }
  double saved = 0;
  GRBgetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_OBJSCALE , & saved );
  if( ( qmax > 1 ) && ( saved == 0 ) ) {
   GRBsetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_OBJSCALE , qmax );
   GRBreset( model , 0 );
   const int status = optimize_model( elapsed_iter );
   GRBsetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_OBJSCALE , saved );
   if( status ) {
    sol_status = decode_grb_error( status );
    return( sol_status );
    }
   sol_int_attr( GRB_INT_ATTR_STATUS , & m_status );
   }
  }

 // the presolve of a QCP turns its quadratic rows into second-order cones,
 // and the barrier may stop on numerical troubles on the cones that it
 // does not meet on the rows, e.g., on the SOCP of the AC network of a
 // UCBlock at some Lagrangian multipliers: one more try without presolve
 if( ( m_status == GRB_NUMERIC ) && ( ! is_mip ) && ( grb_nqcon > 0 ) ) {
  int presolve = 0;
  GRBgetintparam( GRBgetenv( model ) , GRB_INT_PAR_PRESOLVE , & presolve );
  if( presolve ) {
   GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_PRESOLVE , 0 );
   GRBreset( model , 0 );
   int status = optimize_model( elapsed_iter );
   GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_PRESOLVE , presolve );
   if( status ) {
    sol_status = decode_grb_error( status );
    return( sol_status );
    }
   sol_int_attr( GRB_INT_ATTR_STATUS , & m_status );
   }
  }

 // a continuous model on which the solve from scratch too stops on
 // numerical troubles may still be solved with the highest numerical care,
 // which costs too much to ask for at every solve (e.g., the dual simplex
 // with NumericFocus 1 on an infeasible master of a cutting-plane method,
 // which NumericFocus 3 proves infeasible): a last try with it
 if( m_status == GRB_NUMERIC ) {
  int saved = 3;
  GRBgetintparam( GRBgetenv( model ) , GRB_INT_PAR_NUMERICFOCUS , & saved );
  if( ( ! is_mip ) && ( saved < 3 ) ) {
   GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_NUMERICFOCUS , 3 );
   GRBreset( model , 0 );
   const int status = optimize_model( elapsed_iter );
   GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_NUMERICFOCUS , saved );
   if( status ) {
    sol_status = decode_grb_error( status );
    return( sol_status );
    }
   sol_int_attr( GRB_INT_ATTR_STATUS , & m_status );
   }
  }

 // a model that stops on numerical troubles also from scratch may still
 // have a solution, e.g., the incumbent of a MIP: it is given as the one of
 // a GRB_SUBOPTIMAL, i.e., with no accuracy promise and no bound attached
 // to it [see get_lb() and get_ub()], as CPXMILPSolver does with a MIP that
 // CPLEX stops for an error with an integer solution
 int solcount = 0;
 if( ( m_status == GRB_NUMERIC ) &&
     ( ! GRBgetintattr( updated_model() , GRB_INT_ATTR_SOLCOUNT ,
                        & solcount ) ) && ( solcount > 0 ) ) {
  sol_status = kLowPrecision;
  return( sol_status );
  }

 sol_status = decode_model_status( m_status );

 // how far a sub-optimal solution is from optimal, which
 // MILPSolver::compute() compares with the accuracy [see
 // compute_low_precision_dual()]
 if( ( m_status == GRB_SUBOPTIMAL ) && ( ! is_mip ) )
  compute_low_precision_dual();

 // the status is decided by a solve that leaves INFUNBDINFO alone, since
 // on 13.0 the dual simplex answers that a model is optimal when it is
 // unbounded and that parameter is on; the certificate, which only an
 // infeasible or an unbounded model has, comes from a solve of its own,
 // run when it is asked for [see ensure_certificate()]
 if( ( sol_status == kInfeasible ) || ( sol_status == kUnbounded ) ) {
  f_cert_status = m_status;
  f_cert_spent = time_spent();
  }

 // the basis of an optimal solve is given to the next one [see
 // restore_basis()]
 if( m_status == GRB_OPTIMAL ) {
  auto m = updated_model();
  int n = 0 , r = 0;
  if( ( ! GRBgetintattr( m , GRB_INT_ATTR_NUMVARS , & n ) ) &&
      ( ! GRBgetintattr( m , GRB_INT_ATTR_NUMCONSTRS , & r ) ) ) {
   f_vbasis.resize( n );
   f_cbasis.resize( r );
   f_basis_excess = 0;
   if( GRBgetintattrarray( m , GRB_INT_ATTR_VBASIS , 0 , n ,
                           f_vbasis.data() ) ||
       ( r && GRBgetintattrarray( m , GRB_INT_ATTR_CBASIS , 0 , r ,
                                  f_cbasis.data() ) ) ) {
    f_vbasis.clear();
    f_cbasis.clear();
    }
   }
  }

 // what certify_bounds() starts from at the next compute()
 keep_basis( m_status );

 // with intFreeWorkspace, an LP optimal, whose solution is all in X, Pi and
 // RC, or stopped by the cutoff, which has no solution information, does
 // without the workspace of GUROBI until the next solve [see
 // free_workspace()]
 if( free_ws &&
     ( ( m_status == GRB_OPTIMAL ) || ( m_status == GRB_CUTOFF ) ) &&
     ( ! is_qp ) && ( grb_nqcon == 0 ) )
  free_workspace();

 return( sol_status );

 }  // end( GRBMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::keep_basis( int m_status )
{
 f_cert.ready = false;
 if( ( certify_basis <= 0 ) || free_ws || ( sol_status != kOK ) ||
     ( m_status != GRB_OPTIMAL ) ||
     ( ( int_vars > 0 ) && ( relax_int_vars == 0 ) ) || ( numquadrows > 0 ) )
  return;

 auto m = updated_model();
 int n = 0 , r = 0 , mip = 1 , qp = 1 , qcp = 1 , nsos = 1 , ngen = 1;
 int nq = 1 , msense = 1;
 if( GRBgetintattr( m , GRB_INT_ATTR_NUMVARS , & n ) ||
     GRBgetintattr( m , GRB_INT_ATTR_NUMCONSTRS , & r ) ||
     GRBgetintattr( m , GRB_INT_ATTR_IS_MIP , & mip ) ||
     GRBgetintattr( m , GRB_INT_ATTR_IS_QP , & qp ) ||
     GRBgetintattr( m , GRB_INT_ATTR_IS_QCP , & qcp ) ||
     GRBgetintattr( m , GRB_INT_ATTR_NUMSOS , & nsos ) ||
     GRBgetintattr( m , GRB_INT_ATTR_NUMGENCONSTRS , & ngen ) ||
     GRBgetintattr( m , GRB_INT_ATTR_NUMQCONSTRS , & nq ) ||
     GRBgetintattr( m , GRB_INT_ATTR_MODELSENSE , & msense ) ||
     mip || qp || qcp || nsos || ngen || nq )
  return;

 // the columns of GUROBI are those of the Block and the auxiliary ones of
 // the ranged rows [see map_rng_con_aux_var]: blk[ g ] is the column of the
 // Block of the GUROBI column g, or - i - 2 if g is the auxiliary column of
 // the row i
 const std::size_t naux = map_rng_con_aux_var.size();
 if( std::size_t( n ) != std::size_t( numcols ) + naux )
  return;

 std::vector< int > blk( n , -1 );
 f_cert_gcol.resize( numcols );
 for( int j = 0 ; j < numcols ; ++j ) {
  const int g = grb_index_of_variable( j );
  if( ( g < 0 ) || ( g >= n ) || ( blk[ g ] != -1 ) )
   return;
  f_cert_gcol[ j ] = g;
  blk[ g ] = j;
  }

 f_cert_aux.assign( r , -1 );
 f_cert_alpha.assign( r , 0 );
 for( const auto & [ i , g ] : map_rng_con_aux_var ) {
  if( ( i < 0 ) || ( i >= r ) || ( g < 0 ) || ( g >= n ) ||
      ( blk[ g ] != -1 ) || ( f_cert_aux[ i ] != -1 ) )
   return;
  double alpha = 0;
  if( GRBgetcoeff( m , i , g , & alpha ) || ( alpha == 0 ) )
   return;
  f_cert_aux[ i ] = g;
  f_cert_alpha[ i ] = alpha;
  blk[ g ] = - i - 2;
  }

 auto & c = f_cert;
 c.col_value.resize( numcols );
 c.col_dual.resize( numcols );
 c.col_lower.resize( numcols );
 c.col_upper.resize( numcols );
 c.col_cost.resize( numcols );
 c.col_status.resize( numcols );
 c.row_value.resize( r );
 c.row_dual.resize( r );
 c.row_lower.resize( r );
 c.row_upper.resize( r );
 c.row_status.resize( r );
 c.basic.resize( r );

 std::vector< int > vb( n ) , cb( r ) , head( r );
 std::vector< char > sns( r );
 std::vector< double > x( n ) , lb( n ) , ub( n ) , obj( n );
 std::vector< double > rhs( r ) , slack( r );
 f_cert_rc.resize( n );
 if( n && ( GRBgetdblattrarray( m , GRB_DBL_ATTR_X , 0 , n , x.data() ) ||
            GRBgetdblattrarray( m , GRB_DBL_ATTR_RC , 0 , n ,
                                f_cert_rc.data() ) ||
            GRBgetdblattrarray( m , GRB_DBL_ATTR_LB , 0 , n , lb.data() ) ||
            GRBgetdblattrarray( m , GRB_DBL_ATTR_UB , 0 , n , ub.data() ) ||
            GRBgetdblattrarray( m , GRB_DBL_ATTR_OBJ , 0 , n ,
                                obj.data() ) ||
            GRBgetintattrarray( m , GRB_INT_ATTR_VBASIS , 0 , n ,
                                vb.data() ) ) )
  return;
 if( r && ( GRBgetdblattrarray( m , GRB_DBL_ATTR_PI , 0 , r ,
                                c.row_dual.data() ) ||
            GRBgetdblattrarray( m , GRB_DBL_ATTR_RHS , 0 , r ,
                                rhs.data() ) ||
            GRBgetdblattrarray( m , GRB_DBL_ATTR_SLACK , 0 , r ,
                                slack.data() ) ||
            GRBgetcharattrarray( m , GRB_CHAR_ATTR_SENSE , 0 , r ,
                                 sns.data() ) ||
            GRBgetintattrarray( m , GRB_INT_ATTR_CBASIS , 0 , r ,
                                cb.data() ) ||
            GRBgetBasisHead( m , head.data() ) ) )
  return;
 if( GRBgetdblattr( m , GRB_DBL_ATTR_OBJVAL , & c.obj ) )
  return;

 auto status = []( int vbasis ) {
  switch( vbasis ) {
   case( GRB_BASIC ):          return( BasisCert::kBasic );
   case( GRB_NONBASIC_LOWER ): return( BasisCert::kAtLower );
   case( GRB_NONBASIC_UPPER ): return( BasisCert::kAtUpper );
   case( GRB_SUPERBASIC ):     return( BasisCert::kFree );
   default:                    return( BasisCert::kOther );
   }
  };

 for( int j = 0 ; j < numcols ; ++j ) {
  const int g = f_cert_gcol[ j ];
  c.col_value[ j ] = x[ g ];
  c.col_dual[ j ] = f_cert_rc[ g ];
  c.col_lower[ j ] = lb[ g ];
  c.col_upper[ j ] = ub[ g ];
  c.col_cost[ j ] = obj[ g ];
  c.col_status[ j ] = status( vb[ g ] );
  }

 // the rows by their activity, the right-hand side less the slack (and the
 // auxiliary column, if any), within the sides that the sense gives; a
 // nonbasic row is at the side closer to its activity, an equality one at
 // the side that the sign of its dual value gives. A ranged row is the
 // equality a x + alpha s = rhs, with the sides and the status that the
 // auxiliary column s gives to a x [see MILPSolver::slack_row()]; a row no
 // longer ranged keeps s, fixed [see const_modification()]
 const double sgn = msense;
 for( int i = 0 ; i < r ; ++i ) {
  const int g = f_cert_aux[ i ];
  const double alpha = f_cert_alpha[ i ];
  double rho = rhs[ i ];
  c.row_value[ i ] = rhs[ i ] - slack[ i ] - ( ( g >= 0 ) ? alpha * x[ g ]
                                                          : 0 );
  char st;
  if( ( g >= 0 ) && ( sns[ i ] == GRB_EQUAL ) ) {
   if( cb[ i ] == GRB_BASIC )  // a slack fixed at 0, not one of the Block
    return;
   st = slack_row( rhs[ i ] , alpha , lb[ g ] , ub[ g ] , GRB_INFINITY ,
                   status( vb[ g ] ) , c.row_lower[ i ] , c.row_upper[ i ] );
   }
  else {
   if( g >= 0 ) {
    if( ( lb[ g ] != ub[ g ] ) || ( vb[ g ] == GRB_BASIC ) )
     return;
    rho -= alpha * lb[ g ];
    }
   c.row_lower[ i ] = ( sns[ i ] == GRB_LESS_EQUAL ) ? - GRB_INFINITY : rho;
   c.row_upper[ i ] = ( sns[ i ] == GRB_GREATER_EQUAL ) ? GRB_INFINITY
                                                        : rho;
   if( cb[ i ] == GRB_BASIC )
    st = BasisCert::kBasic;
   else
    st = ( std::abs( c.row_value[ i ] - c.row_lower[ i ] ) <=
           std::abs( c.row_value[ i ] - c.row_upper[ i ] ) ) ?
         BasisCert::kAtLower : BasisCert::kAtUpper;
   }
  if( ( st != BasisCert::kBasic ) &&
      ( c.row_lower[ i ] == c.row_upper[ i ] ) )
   st = ( sgn * c.row_dual[ i ] >= 0 ) ? BasisCert::kAtLower
                                       : BasisCert::kAtUpper;
  c.row_status[ i ] = st;
  }

 // the basic variables, in the order of the factorization of GUROBI, which
 // is that of this basis: the auxiliary column of a ranged row stands for
 // the row, with the sign of its coefficient [see MILPSolver::slack_row()]
 f_cert_tau.assign( r , 1 );
 for( int k = 0 ; k < r ; ++k ) {
  if( ( head[ k ] < 0 ) || ( head[ k ] >= n + r ) )
   return;
  if( head[ k ] < n ) {
   const int b = blk[ head[ k ] ];
   if( b >= 0 ) {
    c.basic[ k ] = b;
    if( c.col_status[ b ] != BasisCert::kBasic )
     return;
    continue;
    }
   if( b == -1 )
    return;
   const int i = - b - 2;
   c.basic[ k ] = - i - 1;
   if( c.row_status[ i ] != BasisCert::kBasic )
    return;
   f_cert_tau[ k ] = f_cert_alpha[ i ];
   continue;
   }
  const int i = head[ k ] - n;
  c.basic[ k ] = - i - 1;
  if( ( c.row_status[ i ] != BasisCert::kBasic ) ||
      ( ( f_cert_aux[ i ] >= 0 ) && ( sns[ i ] == GRB_EQUAL ) ) )
   return;
  f_cert_tau[ k ] = logical_sign( sns[ i ] , i , k );
  if( f_cert_tau[ k ] == 0 )
   return;
  }

 // certify_bounds() takes the new bounds from the Block, since digesting
 // them in the model would lose the factorization: the basis is kept only
 // if those of the model are now these, the sides of the ranged rows up to
 // the rounding of their auxiliary columns, and the bounds of the Block
 // are kept, which certify_bounds() compares with the new ones
 std::vector< double > cl , cu , rl , ru;
 if( ! problem_bounds( numcols , r , GRB_INFINITY , cl , cu , rl , ru ) )
  return;
 auto same = []( double u , double v ) {
  return( ( u == v ) ||
          ( std::abs( u - v ) <=
            1e-9 * std::max( { 1.0 , std::abs( u ) , std::abs( v ) } ) ) );
  };
 for( int j = 0 ; j < numcols ; ++j )
  if( ( ! same( cl[ j ] , c.col_lower[ j ] ) ) ||
      ( ! same( cu[ j ] , c.col_upper[ j ] ) ) )
   return;
 for( int i = 0 ; i < r ; ++i )
  if( ( ! same( rl[ i ] , c.row_lower[ i ] ) ) ||
      ( ! same( ru[ i ] , c.row_upper[ i ] ) ) )
   return;
 c.col_lower.swap( cl );
 c.col_upper.swap( cu );
 c.row_lower.swap( rl );
 c.row_upper.swap( ru );

 f_cert_naux = naux;
 c.ready = true;

 }  // end( GRBMILPSolver::keep_basis )

/*--------------------------------------------------------------------------*/

double GRBMILPSolver::logical_sign( char sense , int i , int k )
{
 if( auto it = f_logical_sign.find( sense ) ; it != f_logical_sign.end() )
  return( it->second );

 int r = 0;
 GRBgetintattr( model , GRB_INT_ATTR_NUMCONSTRS , & r );
 int bi = i;
 double one = 1;
 GRBsvec b = { 1 , & bi , & one };
 std::vector< int > ind( r );
 std::vector< double > val( r );
 GRBsvec x = { 0 , ind.data() , val.data() };
 if( GRBFSolve( model , & b , & x ) )
  return( 0 );

 double p = 0;
 for( int t = 0 ; t < x.len ; ++t )
  if( x.ind[ t ] == k )
   p = x.val[ t ];
 const double tau = ( std::abs( p - 1 ) <= 1e-9 ) ? 1 :
                    ( std::abs( p + 1 ) <= 1e-9 ) ? -1 : 0;
 if( tau != 0 )
  f_logical_sign[ sense ] = tau;
 return( tau );

 }  // end( GRBMILPSolver::logical_sign )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::certify_bounds( void )
{
 f_cert_answer = 0;
 auto & c = f_cert;
 if( ! c.ready )
  return( kUnEval );

 if( free_ws || ( numquadrows > 0 ) ||
     ( ( int_vars > 0 ) && ( relax_int_vars == 0 ) ) ) {
  c.ready = false;  // not the problem whose basis is kept
  return( kUnEval );
  }

 // the model as it was solved: GRBupdatemodel() would discard the
 // factorization of its basis, hence the bounds that the Modification have
 // changed are not digested here, and they are read from MILPSolver [see
 // keep_basis()]
 auto m = model;
 int n = 0 , r = 0 , mip = 1 , qp = 1 , msense = 1;
 if( GRBgetintattr( m , GRB_INT_ATTR_NUMVARS , & n ) ||
     GRBgetintattr( m , GRB_INT_ATTR_NUMCONSTRS , & r ) ||
     GRBgetintattr( m , GRB_INT_ATTR_IS_MIP , & mip ) ||
     GRBgetintattr( m , GRB_INT_ATTR_IS_QP , & qp ) ||
     GRBgetintattr( m , GRB_INT_ATTR_MODELSENSE , & msense ) || mip || qp ||
     ( map_rng_con_aux_var.size() != f_cert_naux ) ||
     ( std::size_t( n ) != std::size_t( numcols ) + f_cert_naux ) ||
     ( std::size_t( numcols ) != c.col_value.size() ) ||
     ( std::size_t( r ) != c.row_value.size() ) ) {
  c.ready = false;  // e.g., a row has become ranged, with a new column
  return( kUnEval );
  }

 // the bounds now, those of the columns and of the rows of the Block
 std::vector< double > cl , cu , rl , ru;
 if( ! problem_bounds( numcols , r , GRB_INFINITY , cl , cu , rl , ru ) ) {
  c.ready = false;
  return( kUnEval );
  }

 double ptol = 1e-6;
 double dtol = 1e-6;
 GRBgetdblparam( GRBgetenv( m ) , GRB_DBL_PAR_FEASIBILITYTOL , & ptol );
 GRBgetdblparam( GRBgetenv( m ) , GRB_DBL_PAR_OPTIMALITYTOL , & dtol );

 // the columns of the nonbasic variables that move, in GUROBI
 auto column = [ & ]( const std::vector< int > & cols ,
                      const std::vector< double > & move ,
                      std::vector< double > & rhs ) {
  std::vector< int > ind( r );
  std::vector< double > val( r );
  for( std::size_t h = 0 ; h < cols.size() ; ++h ) {
   int nz = 0 , beg = 0;
   if( GRBgetvars( m , & nz , & beg , ind.data() , val.data() ,
                   f_cert_gcol[ cols[ h ] ] , 1 ) )
    return( false );
   for( int e = 0 ; e < nz ; ++e )
    rhs[ ind[ e ] ] -= val[ e ] * move[ h ];
   }
  return( true );
  };

 // one solve with the factorization of GUROBI, the moves of the activities
 // of the basic rows with the sign of their slacks [see logical_sign()]
 auto solve = [ & ]( std::vector< double > & rhs ,
                     std::vector< double > & w ) {
  std::vector< int > bind;
  std::vector< double > bval;
  for( int i = 0 ; i < r ; ++i )
   if( rhs[ i ] != 0 ) {
    bind.push_back( i );
    bval.push_back( rhs[ i ] );
    }
  GRBsvec b = { int( bind.size() ) , bind.data() , bval.data() };
  std::vector< int > xind( r );
  std::vector< double > xval( r );
  GRBsvec x = { 0 , xind.data() , xval.data() };
  if( GRBFSolve( m , & b , & x ) )
   return( false );
  for( int t = 0 ; t < x.len ; ++t ) {
   if( ( x.ind[ t ] < 0 ) || ( x.ind[ t ] >= r ) )
    return( false );
   w[ x.ind[ t ] ] = f_cert_tau[ x.ind[ t ] ] * x.val[ t ];
   }
  return( true );
  };

 double value = 0;
 const int res = move_basis( cl , cu , rl , ru , msense , GRB_INFINITY ,
                             ptol , dtol , column , solve , value );
 if( res < 0 ) {
  c.ready = false;  // no factorization at hand
  return( kUnEval );
  }

 // the new bounds are digested now, before the solution is kept, which
 // updated_model() would discard; the factorization goes with them, hence
 // the next certify_bounds() needs a new solve
 auto um = updated_model();
 c.ready = false;

 // the attributes of the solution, as free_workspace() keeps them, on all
 // the columns of GUROBI: the reduced costs, as the duals, are those of the
 // solve of the basis
 KeptSolution kept;
 kept.objbound_err = GRB_ERROR_DATA_NOT_AVAILABLE;
 kept.rc = f_cert_rc;
 kept.pi = c.row_dual;

 if( res == 1 ) {  // still optimal: the new solution is the one kept
  // the auxiliary column of a ranged row at the value that the activity of
  // the row gives it in the model as it is now [see keep_basis()]
  kept.x.assign( n , 0 );
  for( int j = 0 ; j < numcols ; ++j )
   kept.x[ f_cert_gcol[ j ] ] = c.col_value[ j ];
  for( int i = 0 ; i < r ; ++i )
   if( const int g = f_cert_aux[ i ] ; g >= 0 ) {
    double rho = 0 , lbg = 0;
    char sn = GRB_EQUAL;
    if( GRBgetdblattrelement( um , GRB_DBL_ATTR_RHS , i , & rho ) ||
        GRBgetcharattrelement( um , GRB_CHAR_ATTR_SENSE , i , & sn ) ||
        GRBgetdblattrelement( um , GRB_DBL_ATTR_LB , g , & lbg ) )
     return( kUnEval );
    kept.x[ g ] = ( sn == GRB_EQUAL ) ?
                  ( rho - c.row_value[ i ] ) / f_cert_alpha[ i ] : lbg;
    }
  kept.status = GRB_OPTIMAL;
  kept.solcount = 1;
  kept.objval = c.obj;
  f_kept = std::move( kept );
  f_kept.valid = true;
  f_cert_answer = 1;
  return( sol_status = kOK );
  }

 // the value of the basic solution is the one of the dual solution of the
 // basis, a bound that may reach the cutoff; there is no primal solution,
 // as after a dual simplex stopped by the Cutoff [see set_lp_cutoff()]
 const double bound = value + constant_value;
 if( ( res == 2 ) &&
     ( ( msense > 0 ) ? ( bound >= UpCutOff ) : ( bound <= LwCutOff ) ) ) {
  kept.status = GRB_CUTOFF;
  kept.solcount = 0;
  kept.objval = std::numeric_limits< double >::quiet_NaN();
  f_kept = std::move( kept );
  f_kept.valid = true;
  f_cert_answer = 2;
  f_cert_bound = bound;
  return( sol_status = kCutOff );
  }

 return( kUnEval );

 }  // end( GRBMILPSolver::certify_bounds )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::optimize_ipm_fallback( void )
{
 auto mdl = updated_model();
 auto menv = GRBgetenv( mdl );

 int method = GRB_METHOD_AUTO;
 GRBgetintparam( menv , GRB_INT_PAR_METHOD , & method );
 if( ( ipm_fallback <= 0 ) || ( method == GRB_METHOD_BARRIER ) )
  return( optimize_model( elapsed_iter ) );

 // the simplex stops at the smaller of the two limits, and only if it is
 // that of intIPMFallback the barrier takes over
 double limit = GRB_INFINITY;
 GRBgetdblparam( menv , GRB_DBL_PAR_ITERATIONLIMIT , & limit );
 const bool own = ( ipm_fallback < limit );
 if( own )
  GRBsetdblparam( menv , GRB_DBL_PAR_ITERATIONLIMIT , ipm_fallback );

 int status = optimize_model( elapsed_iter );

 // the solve may have moved the model to another environment
 menv = GRBgetenv( model );
 if( own )
  GRBsetdblparam( menv , GRB_DBL_PAR_ITERATIONLIMIT , limit );

 int m_status = 0;
 if( status || ( ! own ) ||
     GRBgetintattr( model , GRB_INT_ATTR_STATUS , & m_status ) ||
     ( m_status != GRB_ITERATION_LIMIT ) )
  return( status );

 GRBsetintparam( menv , GRB_INT_PAR_METHOD , GRB_METHOD_BARRIER );
 status = optimize_model( elapsed_iter );
 GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_METHOD , method );
 return( status );
 }

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::set_lp_cutoff( void )
{
 // the cutoff on the bound that the dual simplex certifies: the lower one
 // of a minimization, the upper one of a maximization [see dblUpCutOff and
 // dblLwCutOff in Solver.h]; GUROBI lacks the constant of the objective
 int qp = 0 , qcp = 0;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_IS_QP , & qp );
 GRBgetintattr( updated_model() , GRB_INT_ATTR_IS_QCP , & qcp );
 if( qp || qcp )
  return( false );
 int sense;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_MODELSENSE , & sense );
 const double cut = ( sense == GRB_MINIMIZE ) ? UpCutOff : LwCutOff;
 if( ! std::isfinite( cut ) )
  return( false );

 auto menv = GRBgetenv( model );
 GRBgetdblparam( menv , GRB_DBL_PAR_CUTOFF , & f_saved_cutoff );
 GRBgetintparam( menv , GRB_INT_PAR_METHOD , & f_saved_method );
 GRBgetintparam( menv , GRB_INT_PAR_PRESOLVE , & f_saved_presolve );
 GRBsetdblparam( menv , GRB_DBL_PAR_CUTOFF , cut - constant_value );
 GRBsetintparam( menv , GRB_INT_PAR_METHOD , GRB_METHOD_DUAL );
 // a solve of a presolved model stopped at the cutoff gives no dual
 // solution of the original one, which is what a cut needs
 GRBsetintparam( menv , GRB_INT_PAR_PRESOLVE , 0 );
 return( true );

 }  // end( GRBMILPSolver::set_lp_cutoff )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::reset_lp_cutoff( void )
{
 auto menv = GRBgetenv( model );
 GRBsetdblparam( menv , GRB_DBL_PAR_CUTOFF , f_saved_cutoff );
 GRBsetintparam( menv , GRB_INT_PAR_METHOD , f_saved_method );
 GRBsetintparam( menv , GRB_INT_PAR_PRESOLVE , f_saved_presolve );

 }  // end( GRBMILPSolver::reset_lp_cutoff )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::set_objective_limit( double limit )
{
 // the Cutoff of GUROBI, which lacks the constant of the objective
 int sense;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_MODELSENSE , & sense );
 auto menv = GRBgetenv( model );
 GRBgetdblparam( menv , GRB_DBL_PAR_CUTOFF , & f_saved_est_limit );
 // an infinite Cutoff is none, whatever its sign and the sense
 const double lim = limit - constant_value;
 if( ( std::abs( f_saved_est_limit ) < GRB_INFINITY ) &&
     ( ( sense == GRB_MINIMIZE ) ? ( lim >= f_saved_est_limit )
                                 : ( lim <= f_saved_est_limit ) ) )
  return( false );
 GRBsetdblparam( menv , GRB_DBL_PAR_CUTOFF , lim );
 return( true );

 }  // end( GRBMILPSolver::set_objective_limit )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::reset_objective_limit( void )
{
 GRBsetdblparam( GRBgetenv( model ) , GRB_DBL_PAR_CUTOFF ,
                 f_saved_est_limit );

 }  // end( GRBMILPSolver::reset_objective_limit )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::low_precision_retry( bool set )
{
 auto menv = GRBgetenv( model );
 if( ! set ) {
  if( f_lowprec_presolve >= 0 )
   GRBsetintparam( menv , GRB_INT_PAR_PRESOLVE , f_lowprec_presolve );
  f_lowprec_presolve = -1;
  return( false );
  }

 // only a model ended sub-optimal, and not one without presolve already
 int m_status = 0;
 int presolve = 0;
 if( GRBgetintattr( model , GRB_INT_ATTR_STATUS , & m_status ) ||
     ( m_status != GRB_SUBOPTIMAL ) ||
     GRBgetintparam( menv , GRB_INT_PAR_PRESOLVE , & presolve ) ||
     ( presolve == 0 ) )
  return( false );

 f_lowprec_presolve = presolve;
 GRBsetintparam( menv , GRB_INT_PAR_PRESOLVE , 0 );
 return( true );

 }  // end( GRBMILPSolver::low_precision_retry )

/*--------------------------------------------------------------------------*/

double GRBMILPSolver::low_precision_gap( void )
{
 return( f_lowprec_gap );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::compute_low_precision_dual( void )
{
 f_lowprec_dual = f_lowprec_gap = std::numeric_limits< double >::quiet_NaN();

 int n = 0 , m = 0 , nqc = 0 , nsos = 0 , ngen = 0 , sense = 1;
 if( GRBgetintattr( model , GRB_INT_ATTR_NUMVARS , & n ) ||
     GRBgetintattr( model , GRB_INT_ATTR_NUMCONSTRS , & m ) ||
     GRBgetintattr( model , GRB_INT_ATTR_NUMQCONSTRS , & nqc ) ||
     GRBgetintattr( model , GRB_INT_ATTR_NUMSOS , & nsos ) ||
     GRBgetintattr( model , GRB_INT_ATTR_NUMGENCONSTRS , & ngen ) ||
     GRBgetintattr( model , GRB_INT_ATTR_MODELSENSE , & sense ) ||
     nqc || nsos || ngen || ( n <= 0 ) )
  return;

 // all of it as a minimization: s f, with multipliers s pi
 const double s = ( sense == GRB_MAXIMIZE ) ? -1.0 : 1.0;
 double fx = 0;
 std::vector< double > x( n ) , c( n ) , lb( n ) , ub( n ) , pi( m ) ,
                       rhs( m );
 std::vector< char > rsense( m );
 if( GRBgetdblattr( model , GRB_DBL_ATTR_OBJVAL , & fx ) ||
     GRBgetdblattrarray( model , GRB_DBL_ATTR_X , 0 , n , x.data() ) ||
     GRBgetdblattrarray( model , GRB_DBL_ATTR_OBJ , 0 , n , c.data() ) ||
     GRBgetdblattrarray( model , GRB_DBL_ATTR_LB , 0 , n , lb.data() ) ||
     GRBgetdblattrarray( model , GRB_DBL_ATTR_UB , 0 , n , ub.data() ) )
  return;
 if( m > 0 )
  if( GRBgetdblattrarray( model , GRB_DBL_ATTR_PI , 0 , m , pi.data() ) ||
      GRBgetdblattrarray( model , GRB_DBL_ATTR_RHS , 0 , m , rhs.data() ) ||
      GRBgetcharattrarray( model , GRB_CHAR_ATTR_SENSE , 0 , m ,
                           rsense.data() ) )
   return;

 // the gradient s ( c + ( Q + Q^T ) x ) and the diagonal of the Hessian,
 // which is used only if the Hessian is diagonal
 std::vector< double > g( n ) , h( n , 0.0 );
 for( int j = 0 ; j < n ; ++j )
  g[ j ] = s * c[ j ];
 int nqz = 0;
 GRBgetintattr( model , GRB_INT_ATTR_NUMQNZS , & nqz );
 if( nqz > 0 ) {
  std::vector< int > qr( nqz ) , qc( nqz );
  std::vector< double > qv( nqz );
  if( GRBgetq( model , & nqz , qr.data() , qc.data() , qv.data() ) )
   return;
  bool diagonal = true;
  for( int k = 0 ; k < nqz ; ++k ) {
   g[ qr[ k ] ] += s * qv[ k ] * x[ qc[ k ] ];
   g[ qc[ k ] ] += s * qv[ k ] * x[ qr[ k ] ];
   if( qr[ k ] == qc[ k ] )
    h[ qr[ k ] ] += 2 * s * qv[ k ];
   else
    diagonal = false;
   }
  if( ! diagonal )
   h.assign( n , 0.0 );
  for( int j = 0 ; j < n ; ++j )
   if( h[ j ] < 0 )  // not convex: the linearization bounds nothing
    return;
  }

 // the multipliers of the minimization that fit the senses of the rows,
 // pi' ( b - A x ) and z = g - A' pi
 double bound = s * fx;
 for( int i = 0 ; i < m ; ++i ) {
  pi[ i ] *= s;
  if( ( ( rsense[ i ] == GRB_LESS_EQUAL ) && ( pi[ i ] > 0 ) ) ||
      ( ( rsense[ i ] == GRB_GREATER_EQUAL ) && ( pi[ i ] < 0 ) ) )
   pi[ i ] = 0;
  }
 int nz = 0;
 if( GRBgetvars( model , & nz , nullptr , nullptr , nullptr , 0 , n ) )
  return;
 std::vector< int > beg( n + 1 ) , ind( nz );
 std::vector< double > val( nz );
 if( nz && GRBgetvars( model , & nz , beg.data() , ind.data() , val.data() ,
                       0 , n ) )
  return;
 beg[ n ] = nz;
 std::vector< double > ax( m , 0.0 );
 for( int j = 0 ; j < n ; ++j )
  for( int k = beg[ j ] ; k < beg[ j + 1 ] ; ++k ) {
   ax[ ind[ k ] ] += val[ k ] * x[ j ];
   g[ j ] -= pi[ ind[ k ] ] * val[ k ];
   }
 for( int i = 0 ; i < m ; ++i )
  bound += pi[ i ] * ( rhs[ i ] - ax[ i ] );

 // the minimum over the box of each z_j ( y_j - x_j ) + h_j ( y_j - x_j )^2
 // / 2, at the projection of x_j - z_j / h_j if h_j > 0; a column with no
 // bound on the side z_j points to, where the minimum is - infinity, counts
 // | z_j | max{ 1 , | x_j | } instead, the dual infeasibility at the scale
 // of the solution
 for( int j = 0 ; j < n ; ++j ) {
  const double zj = g[ j ];
  const double lj = ( lb[ j ] <= - GRB_INFINITY ) ? - Inf< double >() : lb[ j ];
  const double uj = ( ub[ j ] >= GRB_INFINITY ) ? Inf< double >() : ub[ j ];
  double y;
  if( h[ j ] > 0 )
   y = std::clamp( x[ j ] - zj / h[ j ] , lj , uj );
  else
   if( zj == 0 )
    continue;
   else
    y = ( zj > 0 ) ? lj : uj;
  if( ! std::isfinite( y ) ) {
   bound -= std::abs( zj ) * std::max( 1.0 , std::abs( x[ j ] ) );
   continue;
   }
  const double dy = y - x[ j ];
  bound += zj * dy + ( h[ j ] > 0 ? h[ j ] * dy * dy / 2 : 0.0 );
  }

 // the dual value is no better than the primal one
 bound = std::min( bound , s * fx );
 f_lowprec_dual = s * bound;
 f_lowprec_gap = s * fx - bound;

 }  // end( GRBMILPSolver::compute_low_precision_dual )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::compute_certificate( int m_status )
{
 auto menv = GRBgetenv( model );

 int infunbd;
 GRBgetintparam( menv , GRB_INT_PAR_INFUNBDINFO , & infunbd );

 int method;
 GRBgetintparam( menv , GRB_INT_PAR_METHOD , & method );

 GRBsetintparam( menv , GRB_INT_PAR_INFUNBDINFO , 1 );

 // the ray of an unbounded model comes out of the primal simplex alone:
 // the barrier has no basis to read it from, and the dual simplex answers
 // that the model is optimal, which it is not [see the comment in
 // guts_of_compute()]
 if( m_status == GRB_UNBOUNDED )
  GRBsetintparam( menv , GRB_INT_PAR_METHOD , GRB_METHOD_PRIMAL );

 // a solve for the ray alone, not one of compute()
 long ray_iter = 0;
 optimize_model( ray_iter );

 menv = GRBgetenv( model );  // the solve may have moved the model
 GRBsetintparam( menv , GRB_INT_PAR_INFUNBDINFO , infunbd );
 GRBsetintparam( menv , GRB_INT_PAR_METHOD , method );

 }  // end( GRBMILPSolver::compute_certificate )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::ensure_certificate( void )
{
 updated_model();  // a change of the model since the solve drops it
 const int m_status = std::exchange( f_cert_status , 0 );
 if( ! m_status )
  return;

 // the solve is given what the compute() that found the status had left
 // of dblMaxTime [see MILPSolver::time_left()]
 const auto start = f_compute_start;
 f_compute_start = std::chrono::steady_clock::now() -
  std::chrono::duration_cast< std::chrono::steady_clock::duration >(
				std::chrono::duration< double >( f_cert_spent ) );
 compute_certificate( m_status );
 f_compute_start = start;

 }  // end( GRBMILPSolver::ensure_certificate )

/*--------------------------------------------------------------------------*/

// what a status that is a failure of the run says before it becomes kError:
// the caller reads a failure and not an answer about the model, and kError
// on its own tells neither which failure it was nor that the model is fine
static int failed( int status , const char * why )
{
 std::cerr << "GRBMILPSolver::decode_model_status: warning: GUROBI stopped on "
           << why << " [status " << status << "], the model was not solved"
           << std::endl;
 return( Solver::kError );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::decode_model_status( int status )
{
 DEBUG_LOG( "GRB_STATUS returned " << status << std::endl );

 /* The following are the symbols that may represent the status of
 * a GUROBI solution as returned by GRBgetintattr( model ,
 * GRB_INT_ATTR_STATUS , model_status ),
 * as listed in GUROBI Callable Library API manual. */
 switch(status) {
  //case( GRB_LOADED )
  case( GRB_OPTIMAL ):
   // Model was solved to optimality (subject to tolerances), and
   // an optimal solution is available.
   return( kOK );
  case( GRB_INFEASIBLE ):
   // Problem was proven to be infeasible.
   return( kInfeasible );
  case( GRB_INF_OR_UNBD ):
   // Model was proven to be either infeasible or unbounded. To
   // obtain a more definitive conclusion, set the DualReductions
   // parameter to 0 and reoptimize
   //!!   return( kInfeasible );
   return( kUnbounded );
  case( GRB_UNBOUNDED ):
   // Model was proven to be unbounded. 
   //!! Important note: an unbounded status indicates the presence of an
   //!! unbounded ray that allows the objective to improve without limit. It
   //!! says nothing about whether the model has a feasible solution. If
   //!! you require information on feasibility, you should set the
   //!! objective to zero and reoptimize
   return( kUnbounded );
  case( GRB_CUTOFF ):
   // the optimal value was proven to be worse than the Cutoff parameter,
   // which is where the cutoff of this Solver is [see set_lp_cutoff()]
   return( kCutOff );
  case( GRB_ITERATION_LIMIT ):
   // Optimization terminated because the total number of simplex
   // iterations performed exceeded the value specified in the
   // IterationLimit parameter, or because the total number of barrier
   // iterations exceeded the value specified in the BarIterLimit parameter
   return( kStopIter );
  case( GRB_NODE_LIMIT ):
   // Optimization terminated because the total number of branch-and-cut nodes
   // explored exceeded the value specified in the NodeLimit parameter
   return( kStopIter );
  case( GRB_TIME_LIMIT ):
   // Optimization terminated because the time expended exceeded the value 
   // specified in the TimeLimit parameter
   return( kStopTime );
  case( GRB_SOLUTION_LIMIT ):
   // Optimization terminated because the number of solutions
   // found reached the value specified in the SolutionLimit parameter
   return( kOK );
  case( GRB_INTERRUPTED ):
   //  Optimization was terminated by the user
   return( failed( status , "the run was interrupted" ) );
  case( GRB_NUMERIC ):
   // Optimization was terminated due to unrecoverable numerical
   // difficulties
   return( failed( status ,
                   "numerical difficulties it cannot recover from" ) );
  case( GRB_SUBOPTIMAL ):
   // Unable to satisfy optimality tolerances; a sub-optimal solution is
   // available, i.e., one with no accuracy promise attached, which is what
   // kLowPrecision says; the status travels up, since LagBFunction returns
   // the one of the Solver of its inner Block verbatim, and the callers
   // read it as inexact information rather than as an error
   return( kLowPrecision );
  case( GRB_INPROGRESS ):
   // An asynchronous optimization call was made, but the 
   // associated optimization run is not yet complete
   return( failed( status , "an asynchronous run that is not over" ) );
  case( GRB_USER_OBJ_LIMIT ):
   // User specified an objective limit (a bound on either the best
   // objective or the best bound), and that limit has been reached
   return( kOK );
  case( GRB_WORK_LIMIT ):
   // Optimization terminated because the work expended exceeded the value
   // specified in the WorkLimit parameter, a deterministic time limit
   return( kStopTime );
  case( GRB_MEM_LIMIT ):
   return( failed( status , "the memory limit" ) );
  default:;
 }

 throw( std::runtime_error(
            "GRBMILPSolver::decode_model_status: "
            "GRB_STATUS returned unknown status " +
            std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::decode_grb_error( int error )
{
 DEBUG_LOG( "GUROBI returned " << error << std::endl );

 /* The following symbols represent error codes returned by GUROBI, for
  * example by GRBoptimize(). Not all codes are
  * returned by all the methods, and it's hard to know what returns what
  * without doing extensive tests. So we are implementing just the ones we
  * encounter as we go. */
 switch( error ) {
  //case( GRB_ERROR_NULL_ARGUMENT ):
  //case( GRB_ERROR_INVALID_ARGUMENT ):
  //case( GRB_ERROR_UNKNOWN_ATTRIBUTE ):
  //case( GRB_ERROR_DATA_NOT_AVAILABLE ):
  //case( GRB_ERROR_INDEX_OUT_OF_RANGE ):
  //case( GRB_ERROR_UNKNOWN_PARAMETER ):
  //case( GRB_ERROR_VALUE_OUT_OF_RANGE ):
  //case( GRB_ERROR_SIZE_LIMIT_EXCEEDED ):
  //case( GRB_ERROR_CALLBACK ):
  //case( GRB_ERROR_FILE_READ ):
  //case( GRB_ERROR_FILE_WRITE ):
  //case( GRB_ERROR_NUMERIC ):
  //case( GRB_ERROR_IIS_NOT_INFEASIBLE ):
  //case( GRB_ERROR_NOT_FOR_MIP ):
  //case( GRB_ERROR_OPTIMIZATION_IN_PROGRESS ):
  //case( GRB_ERROR_DUPLICATES ):
  //case( GRB_ERROR_NODEFILE ):
  //case( GRB_ERROR_Q_NOT_PSD ):
  //case( GRB_ERROR_QCP_EQUALITY_CONSTRAINT ):
  //case( GRB_ERROR_NOT_SUPPORTED ):
  //case( GRB_ERROR_EXCEED_2B_NONZEROS ):
  //case( GRB_ERROR_INVALID_PIECEWISE_OBJ ):
  //case( GRB_ERROR_UPDATEMODE_CHANGE ):
  //case( GRB_ERROR_MODEL_MODIFICATION ):
  //case( GRB_ERROR_TUNE_MODEL_TYPES ):

  // the model does not fit in the memory the process may take: the Solver
  // says that it failed, as below for the license service, rather than
  // taking down the whole computation
  case( GRB_ERROR_OUT_OF_MEMORY ):
   std::cerr << "GRBMILPSolver::decode_grb_error: warning: GUROBI ran out "
                "of memory [GUROBI error " << error
             << "], the model was not solved" << std::endl;
   return( kError );

  // these have nothing to do with the model that was being solved: the
  // license service is unreachable, or it refused the request, which
  // typically happens when too many sessions of the same license are open
  // at the same moment. Nothing can be solved here, but a computation that
  // may have been running for hours is not worth taking down with an
  // exception nobody catches: the Solver just says that it failed, and
  // whoever asked decides what to do
  case( GRB_ERROR_NO_LICENSE ):
  case( GRB_ERROR_NETWORK ):
  case( GRB_ERROR_JOB_REJECTED ):
  case( GRB_ERROR_CSWORKER ):
  case( GRB_ERROR_CLOUD ):
  case( GRB_ERROR_SECURITY ):
   // said out loud, and not only through the status: a failure of the
   // license service is not a failure of the model, and whoever reads a
   // batch of results has no other way of telling the two apart
   std::cerr << "GRBMILPSolver::decode_grb_error: warning: the license "
                "service refused the request [GUROBI error " << error
             << "], the model was not solved" << std::endl;
   return( kError );
  }

 throw( std::runtime_error(
            "GRBMILPSolver::decode_grb_error: "
            "GUROBI returned unmanaged error " +
            std::to_string( error ) ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue GRBMILPSolver::get_lb( void )
{
 OFValue lower_bound = 0;
 int sense;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_MODELSENSE , & sense );

 int m_status;

 switch( sense ) {
  case( GRB_MINIMIZE ):  // Minimization problem- - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): lower_bound = Inf< OFValue >();  break;
    case( kOK ):
    case( kLowPrecision ):
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );
     // stopped by the Cutoff of a dual simplex [see set_lp_cutoff()]: the
     // optimum is proven not to be below it, which is the bound, or below
     // the dual bound of the kept basis [see certify_bounds()]
     if( m_status == GRB_CUTOFF ) {
      lower_bound = ( f_cert_answer == 2 ) ? f_cert_bound : UpCutOff;
      break;
      }

      int convexity;
      GRBgetintparam( GRBgetenv( model ) , GRB_INT_PAR_NONCONVEX ,
                      &convexity );

      // the solution of a model stopped on numerical troubles comes with
      // no bound, as the OBJBOUND of a MIP cannot be trusted there
      if( ( sol_status == kLowPrecision ) && ( m_status == GRB_NUMERIC ) ) {
       lower_bound = -Inf< OFValue >();
       break;
       }

      // a sub-optimal solution of a continuous model whose gap is within
      // the accuracy, which MILPSolver::compute() calls kOK, has the dual
      // value of its multipliers as the bound [see low_precision_gap()]
      if( ( sol_status == kOK ) && ( m_status == GRB_SUBOPTIMAL ) ) {
       lower_bound = std::isnan( f_lowprec_dual ) ? -Inf< OFValue >()
                     : OFValue( f_lowprec_dual + constant_value );
       break;
       }

      if( ( int_vars == 0 || relax_int_vars ) && ( convexity == 0 ) ) {
        // a sub-optimal solution (GRB_SUBOPTIMAL) bounds the optimum only
        // from above: its value is no lower bound, while the OBJBOUND of a
        // sub-optimal MIP, below, still is one
        if( sol_status == kLowPrecision ) {
         lower_bound = -Inf< OFValue >();
         break;
         }
        sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &lower_bound );
        }
      else {
        // OBJBOUND belongs to the branch-and-bound: a model solved without
        // one, which is the case of a continuous problem whenever the
        // NonConvex parameter is not explicitly 0, publishes no bound at
        // all, but GUROBI's infinity or its "undefined", both finite numbers
        // that are no bound. Where the solve ended optimal the optimal value
        // *is* the bound, and reporting -infinity instead throws away what
        // the Solver has proved; otherwise (say, a sub-optimal or stopped
        // solve) there is no bound
        if( sol_dbl_attr( GRB_DBL_ATTR_OBJBOUND , &lower_bound ) ||
            ( std::abs( lower_bound ) >= GRB_INFINITY ) ) {
         if( m_status != GRB_OPTIMAL ) {
          lower_bound = -Inf< OFValue >();
          break;
          }
         sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &lower_bound );
         }
        else {
         // on a continuous QP solved with NonConvex left at -1 GUROBI may
         // publish an OBJBOUND above the value of its own solution, which
         // no lower bound can be: the value of the solution is used then
         double sol_val;
         if( ( ! sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &sol_val ) ) &&
             ( sol_val < lower_bound ) )
          lower_bound = sol_val;
         }
        }

      lower_bound += constant_value;
      break;

    case( kUnEval ): 
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     lower_bound = get_bestbound_callback();
     lower_bound += constant_value;
     break;

    default:
     // If Gurobi does not state that an optimal solution has been found
     // then we do not have enough information to provide a "good" lower bound
     // (the problem may be unbounded and Gurobi has not detected it yet).
     // Therefore, in this case, the lower bound should be -Inf.
     lower_bound = -Inf< OFValue >();
     break;
    }
   break;

  case( GRB_MAXIMIZE ):  // Maximization problem- - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = Inf< OFValue >(); break;
    case( kInfeasible ): lower_bound = -Inf< OFValue >(); break;

    // if the algorithm has been stopped, the bound only exists if a
    // feasible solution has been generated
    case( kLowPrecision ):
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     if( ! has_var_solution() ) {
      lower_bound = - Inf< OFValue >();
      break;
      }

    case( kOK ):
     sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );
     // stopped by the Cutoff of a dual simplex: there is no solution
     if( m_status == GRB_CUTOFF ) {
      lower_bound = - Inf< OFValue >();
      break;
      }
     sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &lower_bound );
     lower_bound += constant_value;
     break;

    case( kUnEval ): 
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     lower_bound = get_bestsol_callback(); // Call specific method
     lower_bound += constant_value;
     break;

    default:
     // Same as above
     lower_bound = -Inf< OFValue >();
     break;
    }
   break;

  default:
   throw( std::runtime_error(
              "GRBMILPSolver::get_lb: Objective type not yet defined" ) );
   break;
  }

 return( safe_bound_or( lower_bound , true ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue GRBMILPSolver::get_ub( void )
{
 OFValue upper_bound = 0;
 int sense;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_MODELSENSE , &sense );

 int m_status;

 switch( sense ) {
  case( GRB_MINIMIZE ):  // Minimization problem- - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): upper_bound = Inf< OFValue >(); break;

    // if the algorithm has been stopped, the bound only exists if a
    // feasible solution has been generated
    case( kLowPrecision ):
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     if( ! has_var_solution() ) {
      upper_bound = Inf< OFValue >();
      break;
      }

    case( kOK ):
     sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );
     // stopped by the Cutoff of a dual simplex: there is no solution
     if( m_status == GRB_CUTOFF ) {
      upper_bound = Inf< OFValue >();
      break;
      }
     sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &upper_bound );
     upper_bound += constant_value;
     break;

    case( kUnEval ): 
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     upper_bound = get_bestsol_callback(); // Call specific method
     upper_bound += constant_value;
     break;

    default:
     // If Gurobi does not state that an optimal solution has been found
     // then we do not have enough information to provide a "good" upper bound
     // (the problem may be unbounded and Gurobi has not detected it yet).
     // Therefore, in this case, the upper bound should be +Inf.
     upper_bound = Inf< OFValue >();
     break;
    }
   break;

  case( GRB_MAXIMIZE ):  // Maximization problem- - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = Inf< OFValue >(); break;
    case( kInfeasible ): upper_bound = -Inf< OFValue >(); break;

    case( kOK ):
    case( kLowPrecision ):
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );
     // stopped by the Cutoff of a dual simplex [see set_lp_cutoff()]: the
     // optimum is proven not to be above it, which is the bound, or above
     // the dual bound of the kept basis [see certify_bounds()]
     if( m_status == GRB_CUTOFF ) {
      upper_bound = ( f_cert_answer == 2 ) ? f_cert_bound : LwCutOff;
      break;
      }
     
     int convexity;
     GRBgetintparam( GRBgetenv( model ) , GRB_INT_PAR_NONCONVEX , &convexity );

     // as in get_lb(): no bound with a model stopped on numerical troubles
     if( ( sol_status == kLowPrecision ) && ( m_status == GRB_NUMERIC ) ) {
      upper_bound = Inf< OFValue >();
      break;
      }

     // as in get_lb(): the dual value of a sub-optimal solution within the
     // accuracy
     if( ( sol_status == kOK ) && ( m_status == GRB_SUBOPTIMAL ) ) {
      upper_bound = std::isnan( f_lowprec_dual ) ? Inf< OFValue >()
                    : OFValue( f_lowprec_dual + constant_value );
      break;
      }

     if( ( int_vars == 0 || relax_int_vars ) && ( convexity == 0 ) ) {
        // a sub-optimal solution (GRB_SUBOPTIMAL) bounds the optimum only
        // from below: its value is no upper bound, while the OBJBOUND of a
        // sub-optimal MIP, below, still is one
        if( sol_status == kLowPrecision ) {
         upper_bound = Inf< OFValue >();
         break;
         }
        sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &upper_bound );
        }
      else
        // as in get_lb(): no OBJBOUND is the optimal value if optimal and
        // no bound otherwise
        if( sol_dbl_attr( GRB_DBL_ATTR_OBJBOUND , &upper_bound ) ||
            ( std::abs( upper_bound ) >= GRB_INFINITY ) ) {
         if( m_status != GRB_OPTIMAL ) {
          upper_bound = Inf< OFValue >();
          break;
          }
         sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &upper_bound );
         }
        else {
         // as in get_lb(): an OBJBOUND below the value of the solution is
         // no upper bound, and the value of the solution is used then
         double sol_val;
         if( ( ! sol_dbl_attr( GRB_DBL_ATTR_OBJVAL , &sol_val ) ) &&
             ( sol_val > upper_bound ) )
          upper_bound = sol_val;
         }
     upper_bound += constant_value;
     break;

    case( kUnEval ): 
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     upper_bound = get_bestbound_callback();
     upper_bound += constant_value;
     break;


    default:
     // Same as above
     upper_bound = Inf< OFValue >();
     break;
    }
   break;

   // Sense not defined
 default:
  throw( std::runtime_error(
             "GRBMILPSolver::get_ub: Objective type not yet defined" ) );
 }

 return( safe_bound_or( upper_bound , false ) );
 }

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 int n_solution;
 int status = sol_int_attr( GRB_INT_ATTR_SOLCOUNT , & n_solution );

 if( status )
  throw( std::runtime_error(
             "GRBMILPSolver::has_var_solution: "
             "an error occurred in getting GRB_SOLCOUNT" ) );

 if( n_solution > 0 ) // there is at least a solution
   return( true );
 else // no solution found
   return( false );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue GRBMILPSolver::get_var_value( void )
{
 int objsense;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_MODELSENSE , & objsense );

 switch( objsense ) {
  case( GRB_MINIMIZE ): return( get_ub() );
  case( GRB_MAXIMIZE ): return( get_lb() );
  default:
   throw( std::runtime_error(
              "GRBMILPSolver::get_var_value: "
              "Objective type not yet defined" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::get_col_solution( std::vector< double > & x )
{
 PhaseTimer timer( *this , ePhaseSolution );
 const int tot_grb_vars = numcols + int( map_rng_con_aux_var.size() );
 std::vector< double > x_grb( tot_grb_vars , 0 );

 if( sol_dbl_attrarray( GRB_DBL_ATTR_X , 0 , tot_grb_vars , x_grb.data() ) )
  throw( std::runtime_error(
             "GRBMILPSolver::get_col_solution: "
             "unable to get the solution with GRB_DBL_ATTR_X" ) );

 grb_to_cols( x_grb , x );

 zero_backend_cols( x );  // the columns of the back-end
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 std::vector< double > x;
 get_col_solution( x );
 MILPSolver::write_var_solution( x , solc );
 }

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::has_var_direction( void )
{
 ensure_certificate();  // if the last solve awaits it
 int isMIP = 1;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_IS_MIP , &isMIP );

 if( ( isMIP ) ) {
 // The model is a MIP
    
    std::string msg = std::string("GRBMILPSolver Warning [")
      + __func__
      + "]: Unbounded direction is available only for LP models. \n";
    
    // Print warning message in Gurobi log
    GRBmsg( GRBgetenv(model), msg.c_str() );

    // Print warning message in MILPSolver DEBUG
    DEBUG_LOG( msg.c_str() );
  
    return( false );  
  }


 // Sometimes we could be interested in retrieveing dual values also for 
 // unfeasible model to prove dual unboundness
 int m_status;
 sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );

 std::vector< double > ray( numcols + map_rng_con_aux_var.size() , 0 );

 if( ( m_status != GRB_UNBOUNDED ) ||
     GRBgetdblattrarray( updated_model() , GRB_DBL_ATTR_UNBDRAY , 0 ,
                         int( ray.size() ) , ray.data() ) ) {

    std::string msg = std::string("GRBMILPSolver Warning [")
      + __func__ + "]: the model has no unbounded direction to give"". \n";

    // Print warning message in Gurobi log
    GRBmsg( GRBgetenv(model), msg.c_str() );

    // Print warning message in MILPSolver DEBUG
    DEBUG_LOG( msg.c_str() );
    
    return( false );
 }

 return( true );
}

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::get_var_direction( Configuration * dirc )
{
 ensure_certificate();  // if the last solve awaits it
 const int tot_grb_vars = numcols + int( map_rng_con_aux_var.size() );
 std::vector< double > x;
 std::vector< double > x_grb( tot_grb_vars , 0 );
 
 if( GRBgetdblattrarray( updated_model() , GRB_DBL_ATTR_UNBDRAY , 0 ,
                         tot_grb_vars , x_grb.data() ) )
  throw( std::runtime_error(
             "GRBMILPSolver::get_var_direction: "
             "unable to get the unbounded direction "
             "with GRB_DBL_ATTR_UNBDRAY" ) );
 
 grb_to_cols( x_grb , x );

 MILPSolver::write_var_solution( x , dirc );
}

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 int isMIP = 1;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_IS_MIP , &isMIP );

 if( ( isMIP ) ) {
    // The model is a MIP
    std::string msg = std::string("GRBMILPSolver Warning [")
      + __func__ + "]: Dual solution for MIP model not available. \n";

    // Print warning message in Gurobi log
    GRBmsg( GRBgetenv(model), msg.c_str() );

    // Print warning message in MILPSolver DEBUG
    DEBUG_LOG( msg.c_str() );
    return( false );  
  }


  // Sometimes we could be interested in retrieveing dual values also for 
  // unfeasible model to prove dual unboundness
 int m_status;
 sol_int_attr( GRB_INT_ATTR_STATUS , &m_status );

 std::vector< double > farkas( numrows , 0 );

 if( ( m_status == GRB_INFEASIBLE || m_status == GRB_INF_OR_UNBD ||
        m_status == GRB_UNBOUNDED ) &&
     GRBgetdblattrarray( updated_model() , GRB_DBL_ATTR_FARKASDUAL , 0 ,
                         numrows , farkas.data() ) ) {

    // Warning message
    std::string msg = std::string("GRBMILPSolver Warning [")
      + __func__ + "]: the model has no dual solution to give.\n";

    // Print warning message in Gurobi log
    GRBmsg( GRBgetenv(model), msg.c_str() );

    // Print warning message in MILPSolver DEBUG
    DEBUG_LOG( msg.c_str() );
    
    return( false );
 }

 if( grb_nqcon > 0 ) {
  int qcp_dual;
  GRBgetintparam( GRBgetenv( model ) , GRB_INT_PAR_QCPDUAL , & qcp_dual );
  if( ! qcp_dual ) {
    // Warning message
    std::string msg = std::string("GRBMILPSolver Warning [")
      + __func__ + "]: To retrieve the dual solution of a "
      "QCP model, the attribute QCPDUAL must be set to 1. \n";

    // Print warning message in Gurobi log
    GRBmsg( GRBgetenv(model), msg.c_str() );

    // Print warning message in MILPSolver DEBUG
    DEBUG_LOG( msg.c_str() );

    return( false );
  }
 }

 // We have also to take into account the possibility that sometimes due to
 // numerical issue the Pi and Rc attributes are not available even when 
 // properly setting all the parameters. A model with no rows has no Pi to
 // probe, and asking for the first one fails with DATA_NOT_AVAILABLE: its
 // dual solution is all in the reduced costs, which are probed instead.
 std::vector< double > small_pi( 1 , 0 );
 if( int status = sol_dbl_attrarray( numrows ? GRB_DBL_ATTR_PI
                                               : GRB_DBL_ATTR_RC , 0 ,
                                       1 , small_pi.data() ) ) {
  // Warning message
  std::string msg = std::string("GRBMILPSolver Warning [")
    + __func__ + "]: Query of dual values with attributes GRB_PI " 
    "returned status" + std::to_string( status ) + ".\n";

  // Print warning message in Gurobi log
  GRBmsg( GRBgetenv(model), msg.c_str() );

  // Print warning message in MILPSolver DEBUG
  DEBUG_LOG( msg.c_str() );

  return( false );
  }

 return( true );
}

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::is_dual_feasible( void )
{
 // The contract of is_dual_feasible() is to tell whether the CURRENT
 // solution maintained by the solver (the one accessible during a
 // callback) is provably dual-feasible. Gurobi has no API equivalent
 // to CPLEX's CPXsolninfo for this query, so the only safe answer is
 // a conservative `false`: any attempt to derive dual-feasibility
 // from the global status code / solution count would conflate
 // primal feasibility with dual feasibility, which is unsound.
 return( false );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 // the linear rows of GUROBI are those of the problem but the quadratic
 // ones, which are quadratic constraints only [see grb_add_qrow()]; a row
 // of a (D)QuadFunction with no quadratic part is a linear row
 const int nlin = numrows - int( grb_qrows.size() );
 std::vector< double > pi( numrows , 0 );
 std::vector< double > pi_grb( nlin , 0 );
 std::vector< double > dj;
 std::vector< double > dj_grb( numcols + map_rng_con_aux_var.size() , 0 );

 if( nlin > 0 )
  if( sol_dbl_attrarray( GRB_DBL_ATTR_PI , 0 , nlin , pi_grb.data() ) )
   throw( std::runtime_error(
              "GRBMILPSolver::get_dual_solution: "
              "unable to get dual values querying GRB_PI" ) );

 if( sol_dbl_attrarray( GRB_DBL_ATTR_RC , 0 , int( dj_grb.size() ) ,
                        dj_grb.data() ) )
  throw( std::runtime_error(
             "GRBMILPSolver::get_dual_solution: "
             "unable to get reduced costs querying GRB_RC" ) );

 grb_to_cols( dj_grb , dj );

 std::vector< double > pi_quad( grb_nqcon , 0 );
 if( grb_nqcon &&
     GRBgetdblattrarray( updated_model() , GRB_DBL_ATTR_QCPI , 0 ,
                         grb_nqcon , pi_quad.data() ) )
  throw( std::runtime_error(
             "GRBMILPSolver::get_dual_solution: "
             "unable to get quadratic dual values querying GRB_QCPI" ) );

 // a ranged quadratic row has the sum of the duals of its two sides
 for( int i = 0 , l = 0 ; i < numrows ; ++i )
  if( ! is_quad_row( i ) )
   pi[ i ] = pi_grb[ l++ ];
  else {
   pi[ i ] = pi_quad[ grb_qcon[ i ] ];
   if( std::binary_search( grb_qranged.begin() , grb_qranged.end() , i ) )
    pi[ i ] += pi_quad[ grb_qcon[ i ] + 1 ];
   }

 // Call the method of the base class
 MILPSolver::write_dual_solution( pi , dj , solc );
}

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::has_dual_direction( void )
{
 ensure_certificate();  // if the last solve awaits it
 double proof;
 std::vector< double > y( numrows , 0 );

 int model_status;
 sol_int_attr( GRB_INT_ATTR_STATUS , & model_status );

 switch( model_status ) {
  case( GRB_INFEASIBLE ):
  case( GRB_INF_OR_UNBD ):
  case( GRB_UNBOUNDED ):  break;
  default:
    // Warning message
    std::string msg = std::string("GRBMILPSolver Warning [")
      + __func__ + "]: No dual ray can be retrieved unless the "
      "model status is infeasible or unbounded. \n";

    // Print warning message in Gurobi log
    GRBmsg( GRBgetenv(model), msg.c_str() );

    // Print warning message in MILPSolver DEBUG
    DEBUG_LOG( msg.c_str() );

    return( false );                       
 }

 if( GRBgetdblattrarray( updated_model() , GRB_DBL_ATTR_FARKASDUAL , 0 ,
                         numrows , y.data() ) ) {
    // Warning message
    std::string msg = std::string("GRBMILPSolver Warning [") 
      + __func__ + "]: the model has no dual ray to give.\n";

    // Print warning message in Gurobi log
    GRBmsg( GRBgetenv( model ) ,  msg.c_str() );

    // Print warning message in MILPSolver DEBUG
    DEBUG_LOG( msg.c_str() );

  return( false );
 }
 
 return( true );
}

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::get_dual_direction( Configuration * dirc )
{
 ensure_certificate();  // if the last solve awaits it
 const int tot_grb_vars = numcols + int( map_rng_con_aux_var.size() );
 std::vector< double > y( numrows , 0 );
 std::vector< double > dj;
 std::vector< double > dj_grb( tot_grb_vars , 0 );

 double proof;

 // FARKASDUAL gives a Farkas certificate y such that y' * A * x <= y' * b
 // holds for no x within the bounds, with y[ i ] >= 0 on a <= constraint
 // and y[ i ] <= 0 on a >= one, FARKASPROOF being by how much it is
 // violated; flipped below, it gives y' * A * x >= y' * b, with
 // y[ i ] <= 0 on a <= constraint and y[ i ] >= 0 on a >= one

 int status_proof = GRBgetdblattr( updated_model() ,
                                   GRB_DBL_ATTR_FARKASPROOF , & proof );
 int status_y = GRBgetdblattrarray( updated_model() ,
                                    GRB_DBL_ATTR_FARKASDUAL , 0 , numrows ,
                                    y.data() );

 // reverse the sign of y due to Gurobi approach
 for( auto i = y.begin() ; i != y.end() ; ++i  )
  *i = -*i;

 // FARKASPROOF is the value the dual objective takes along the certificate,
 // in the sign convention y has after the flip above, i.e. the vector handed
 // to write_dual_solution() below, which writes it negated in the Block: for
 // min 0 s.t. x >= 2 , x <= -3 with x free, FARKASDUAL is ( -1 , 1 ), the
 // flipped y is ( 1 , -1 ) and FARKASPROOF is 5 = y' b. Hence it is recorded
 // as it is [see MILPSolver::f_dual_direction_value]; it stays NaN when the
 // certificate is not there, which is the empty-domain case below
 if( status_proof == 0 )
  f_dual_direction_value = proof;

 if( status_proof != 0 || status_y != 0 ) {
  // Gurobi could not return a Farkas certificate. This is expected when the
  // model is infeasible because of an EMPTY VARIABLE DOMAIN (some column has
  // lb > ub) rather than a row conflict: infeasibility is then proven by bound
  // propagation, with no simplex/barrier basis, so FARKASDUAL is unavailable
  // (GRB_ERROR_DATA_NOT_AVAILABLE). This case legitimately arises from the
  // ranged-constraint encoding used here: an inverted range lhs > rhs turns
  // the auxiliary slack bound into [ 0 , rhs - lhs ] < 0, an empty domain.
  // The Farkas ray of such a self-contradictory row projects onto the base
  // ( row , column ) dual space as the zero vector: the row is stored once and
  // its certificate needs both sides ( a'x >= lhs and a'x <= rhs ) with equal
  // weight, whose scalar net is 0, and no variable bound participates.
  // Consumers that need the non-trivial content (e.g. BendersBFunction)
  // reconstruct it from the inverted-row data itself. Hence we fall back to
  // y = 0 and let the reduced costs be computed as dj = c - A' y = c below,
  // exactly as CPXdjfrompi() yields for the same model. This is done only when
  // the model is genuinely infeasible with an empty column domain; any other
  // failure is a real error and is re-thrown.
  int model_status = -1;
  sol_int_attr( GRB_INT_ATTR_STATUS , & model_status );

  bool empty_domain = false;
  if( model_status == GRB_INFEASIBLE ) {
   std::vector< double > lbnd( tot_grb_vars , 0 ) , ubnd( tot_grb_vars , 0 );
   if( ( GRBgetdblattrarray( updated_model() ,
                             GRB_DBL_ATTR_LB , 0 , tot_grb_vars ,
                             lbnd.data() ) == 0 ) &&
       ( GRBgetdblattrarray( updated_model() ,
                             GRB_DBL_ATTR_UB , 0 , tot_grb_vars ,
                             ubnd.data() ) == 0 ) )
    for( int j = 0 ; j < tot_grb_vars ; ++j )
     if( lbnd[ j ] > ubnd[ j ] ) { empty_domain = true; break; }
   }

  if( ! empty_domain )
   throw( std::runtime_error(
              "GRBMILPSolver::get_dual_direction: "
              "an error occurred in getting Farkas certificate" ) );

  // defensive: FARKASDUAL left y untouched, make the zero ray explicit
  std::fill( y.begin() , y.end() , 0.0 );
  }

 // the multipliers of the columns are - A' y, the ray of the homogeneous
 // system, accumulated below from zero: the RC attribute refers to the last
 // simplex iterate w.r.t. the original objective and is unrelated to the
 // Farkas certificate
 std::fill( dj_grb.begin() , dj_grb.end() , 0.0 );

 {
  int nnz = 0;
  if( GRBgetvars( updated_model() , & nnz , nullptr , nullptr , nullptr , 0 ,
                  tot_grb_vars ) )
   throw( std::runtime_error(
              "GRBMILPSolver::get_dual_direction: "
              "GRBgetvars (count) failed" ) );
  std::vector< int > vbeg( tot_grb_vars , 0 );
  std::vector< int > vind( nnz , 0 );
  std::vector< double > vval( nnz , 0 );
  if( nnz > 0 &&
      GRBgetvars( updated_model() ,
                  & nnz , vbeg.data() , vind.data() , vval.data() ,
                  0 , tot_grb_vars ) )
   throw( std::runtime_error(
              "GRBMILPSolver::get_dual_direction: GRBgetvars failed" ) );
  for( int j = 0 ; j < tot_grb_vars ; ++j ) {
   int end = ( j + 1 < tot_grb_vars ) ? vbeg[ j + 1 ] : nnz;
   for( int k = vbeg[ j ] ; k < end ; ++k )
    dj_grb[ j ] -= vval[ k ] * y[ vind[ k ] ];
   }
  }

 grb_to_cols( dj_grb , dj );

 // Call the method of the base class
 MILPSolver::write_dual_solution( y , dj , dirc , true );
}

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::write_lp( const std::string & filename )
{
 // the format is chosen from the extension of the file, so a name that has
 // none is written as an LP
 std::string name = filename;
 if( name.find_last_of( '.' ) == std::string::npos )
  name += ".lp";

 GRBwrite( updated_model() , name.c_str() );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::grb_index_of_variable( const ColVariable * var ) const
{
 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )
  return( idx );

 // Call the method to skip auxiliary variables
 int new_idx = grb_index_of_variable( idx );

 return( new_idx );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::grb_index_of_variable( int old_idx ) const
{
 if( old_idx >= numcols )
  throw( std::runtime_error(
             "GRBMILPSolver::grb_index_of_variable: "
             "index is out of range" ) );

 if( map_rng_con_aux_var.empty() )
  return( old_idx );

 // with a_0 < a_1 < ... the GUROBI columns of the slacks of the ranged
 // rows, the column of old_idx is old_idx + j, j being the number of i
 // such that a_i - i <= old_idx, as a_i - i is nondecreasing [see
 // f_aux_shift]
 if( ! f_aux_valid ) {
  f_aux_shift.resize( map_rng_con_aux_var.size() );
  for( int i = 0 ; i < int( f_aux_shift.size() ) ; ++i )
   f_aux_shift[ i ] = map_rng_con_aux_var[ i ].second - i;
  f_aux_valid = true;
  }

 return( old_idx + int( std::upper_bound( f_aux_shift.begin() ,
                                          f_aux_shift.end() , old_idx ) -
                        f_aux_shift.begin() ) );

 }  // end( GRBMILPSolver::grb_index_of_variable( int ) )

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::grb_index_of_dynamic_variable( const ColVariable * var )
 const
{
 auto idx = index_of_dynamic_variable( var );
 if( idx == Inf< int >() )
  return( idx );

 // resolve the true Gurobi column of the ( dynamic ) variable by skipping the
 // aux var columns. this is exactly the same computation done for any
 // variable, hence it is delegated to grb_index_of_variable( int ), which
 // walks the whole set of aux vars ( ranged + quadratic ) merged by ascending
 // column index. an earlier version started the ranged scan at
 // last_static_rng_con as an "optimization", which both mis-counts the
 // static ranged aux vars and reads map_rng_con_aux_var[ -1 ] when no static
 // ranged constraint exists
 return( grb_index_of_variable( idx ) );
}

/*--------------------------------------------------------------------------*/

 int GRBMILPSolver::grb_index_of_linear_constraint(
                                          const FRowConstraint * con ) const
{
 auto idx = index_of_constraint( con );
 if( idx == Inf< int >() )
  return( idx );

 // the quadratic rows have no linear row in GUROBI [see grb_add_qrow()]
 if( is_quad_row( idx ) )
  throw( std::runtime_error(
             "GRBMILPSolver::grb_index_of_linear_constraint: "
             "the row is quadratic" ) );

 return( grb_linear_row( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

void GRBMILPSolver::var_modification( const VariableMod * mod )
{
 bool was_mip = int_vars > 0;  // was a MIP before the change

 // call the method of MILPSolver to update dictionaries (and int_vars)
 MILPSolver::var_modification( mod );

 bool is_mip = int_vars > 0;  // is a MIP after the change

 auto var = static_cast< const ColVariable * >( mod->variable() );
 auto idx = grb_index_of_variable( var );
 if( idx == Inf< int >() )  // the Variable is not (yet) there (?)
  return;                   // nothing to do
 idx = grb_col( idx );
        
 // react to changes in the integrality - - - - - - - - - - - - - - - - - - -
 if( ColVariable::is_integer( mod->old_state() ) !=
     ColVariable::is_integer( mod->new_state() ) ) {

  // construct new variable type
  char new_ctype;
  if( var->is_integer() && ( ! relax_int_vars ) ) {
   if( var->is_unitary() && var->is_positive() )
    new_ctype = GRB_BINARY; // Binary
   else
    new_ctype = GRB_INTEGER; // Integer
   }
  else
   new_ctype = GRB_CONTINUOUS;  // Continuous

  GRBsetcharattrelement( model , GRB_CHAR_ATTR_VTYPE , idx , new_ctype );
  }   // end( if( new integrality != old integrality ) )

 // react to fix / unfix- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( Variable::is_fixed( mod->old_state() ) !=
     Variable::is_fixed( mod->new_state() ) ) {
  if( Variable::is_fixed( mod->new_state() ) ) {  // fix the variable
    std::array< double , 1 > bd = { var->get_value() };
    GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , idx , bd[ 0 ] );
    GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , idx , bd[ 0 ] );
    }
   else {                                         // un fix the variable
    auto bd = GRBMILPSolver::get_problem_bounds( *var );
    GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , idx , bd[ 0 ] );
    GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , idx , bd[ 1 ] );
    }
  }
 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;
 }  // end( GRBMILPSolver::var_modification )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::objective_modification( const ObjectiveMod * mod )
{
 // call the method of MILPSolver to update sense direction
 MILPSolver::objective_modification( mod );

 /* ObjectiveMod class does not include any modification types except
  * for eSetMin and eSetMax.
  * To change OF coefficients, a FunctionMod must be used. */

 switch( mod->type() ) {
  case( ObjectiveMod::eSetMin ):
   GRBsetintattr( model , GRB_INT_ATTR_MODELSENSE , GRB_MINIMIZE );
   break;
  case( ObjectiveMod::eSetMax ):
   GRBsetintattr( model , GRB_INT_ATTR_MODELSENSE , GRB_MAXIMIZE );
   break;
  default:
   throw( std::invalid_argument(
              "GRBMILPSolver::objective_modification: "
              "invalid type of ObjectiveMod" ) );
  }
 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::make_free_row( int index )
{
 auto it_rng = std::find_if( map_rng_con_aux_var.begin() ,
                             map_rng_con_aux_var.end() ,
                             [ index ]( const std::pair< int , int > & elem ) {
                              return( elem.first == index );
                              } );

 int idx_aux_var;
 if( it_rng == map_rng_con_aux_var.end() ) {
  // a new slack with coefficient 1, as that of a ranged row [see
  // const_modification()]; its column is the last one, and the map stays
  // sorted by it
  idx_aux_var = new_col();
  GRBaddvar( model , 0 , nullptr , nullptr , 0.0 , -GRB_INFINITY ,
             GRB_INFINITY , GRB_CONTINUOUS , nullptr );
  double one = 1.0;
  int gaux = grb_col( idx_aux_var );
  GRBchgcoeffs( model , 1 , & index , & gaux , & one );
  map_rng_con_aux_var.push_back( { index , idx_aux_var } );
  f_aux_valid = false;
  }
 else {
  idx_aux_var = it_rng->second;
  const int gaux = grb_col( idx_aux_var );
  GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , gaux , -GRB_INFINITY );
  GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , gaux , GRB_INFINITY );
  }

 GRBsetcharattrelement( model , GRB_CHAR_ATTR_SENSE , index , GRB_EQUAL );
 GRBsetdblattrelement( model , GRB_DBL_ATTR_RHS , index , 0.0 );
 f_model_dirty = true;

 }  // end( GRBMILPSolver::make_free_row )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::const_modification( const ConstraintMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::const_modification( mod );

 /* To change the coefficients, a FunctionMod must be used. */

 auto * con = memo_cast< FRowConstraint * >( mod->constraint() );
 if( ! con )  // this should not happen
  return;     // but in case, nothing to do

 int index = grb_index_of_linear_constraint( con );
 if( index == Inf< int >() )  // the FRowConstraint is not (yet?) there
  return;                     // nothing to do
 char sense;
 double rhs;
 double rngval;

 RowConstraint::RHSValue con_lhs = NAN;
 RowConstraint::RHSValue con_rhs = NAN;

 // find if con is a ranged constraint
 auto it_rng = std::find_if( map_rng_con_aux_var.begin(),
                             map_rng_con_aux_var.end(),
    [&index]( std::pair< int , int > const& elem ) {
    return( elem.first == index );
  });
 // 0 isn't a ranged constraint
 bool is_rng = ( it_rng != map_rng_con_aux_var.end() );

 switch( mod->type() ) {
  case( ConstraintMod::eRelaxConst ):
   // a relaxed row is a free one [see make_free_row()]
   make_free_row( index );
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

   con_lhs = con->get_lhs();
   con_rhs = con->get_rhs();

   // a row that is still relaxed, or has no finite side, stays free
   if( con->is_relaxed() || ( ( con_lhs == -Inf< double >() ) &&
                              ( con_rhs == Inf< double >() ) ) ) {
    make_free_row( index );
    break;
    }

   if( con_lhs == con_rhs ) {
    sense = GRB_EQUAL;
    rhs = con_rhs;
    }
   else
    if( con_lhs == -Inf< double >() ) {
     sense = GRB_LESS_EQUAL;
     rhs = con_rhs;
     }
    else
     if( con_rhs == Inf< double >() ) {
      sense = GRB_GREATER_EQUAL;
      rhs = con_lhs;
      }
     else {
      sense = 'R';
      rhs = con_rhs;
      rngval = con_rhs - con_lhs;
      }
   
   if( sense != 'R' ) {
    GRBsetcharattrelement( model , GRB_CHAR_ATTR_SENSE , index , sense );
    GRBsetdblattrelement( model , GRB_DBL_ATTR_RHS , index , rhs );
    
    if( is_rng ) {
     // we are modifying a previously ranged constraint into a non-ranged one.
     // We allow this to happen, but we have to fix the auxiliary slack
     // variable to 0 (UB = 0), so that the equality  a'x + s = rhs  reduces
     // to  a'x = rhs  (rngval is not even defined on this non-ranged branch)
     const int gaux = grb_col( ( *it_rng ).second );
     GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , gaux , 0.0 );
     GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , gaux , 0.0 );
    }
   }
   else{
    int idx_aux_var;

    if( ! is_rng ) {
     // convert a non-ranged constraint into a ranged one. Gurobi has no
     // "range" sense to set on an existing row: it models a ranged
     // constraint  lhs <= a'x <= rhs  as the equality  a'x + s = rhs  with
     // an auxiliary slack variable s in [ 0 , rhs - lhs ] (the same
     // representation GRBaddrangeconstr() produces, see the loading code and
     // the already-ranged case just below: sense '=', row RHS = rhs, slack
     // UB = rngval). Add that slack, give it a +1 coefficient in this row,
     // and record the ( constraint , aux var ) pair so that the solution and
     // dual extraction keep skipping the slack column.
     idx_aux_var = new_col();
     GRBaddvar( model , 0 , nullptr , nullptr , 0.0 , 0.0 , rngval ,
                GRB_CONTINUOUS , nullptr );
     double one = 1.0;
     int gaux = grb_col( idx_aux_var );
     GRBchgcoeffs( model , 1 , & index , & gaux , & one );
     // the map is kept sorted by aux var index (ascending), as the
     // solution/dual extraction walks it together with the column index; the
     // new slack has the largest index so far, hence it goes at the back
     map_rng_con_aux_var.push_back( { index , idx_aux_var } );
     f_aux_valid = false;
     }
    else
     idx_aux_var = ( *it_rng ).second;

    const int gaux = grb_col( idx_aux_var );
    GRBsetcharattrelement( model , GRB_CHAR_ATTR_SENSE , index , GRB_EQUAL );
    GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , gaux , 0.0 );
    GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , gaux , rngval );
    GRBsetdblattrelement( model , GRB_DBL_ATTR_RHS , index , rhs );
   }

   // the query above consumed the mark, and everything after it changed the
   // model again [see add_dynamic_constraint() for the same pattern]
   f_model_dirty = true;

   break;

  default:
   throw( std::invalid_argument(
              "GRBMILPSolver::const_modification: "
              "invalid type of ConstraintMod" ) );
  }

 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;

 }  // end( GRBMILPSolver::const_modification )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::bound_modification( const OneVarConstraintMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::bound_modification( mod );

 /* One ColVariable can have more active OneVarConstraints, so each time we
  * modify one of them we have to check if LHS and RHS of the Variable
  * actually change (as they may not). */

 static std::array< char , 2 > lu = { 'L' , 'U' };

 auto con = static_cast< OneVarConstraint * >( mod->constraint() );
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 // fixed variables are implemented in GRBMILPSolver by changing the bounds;
 // therefore, actual changes of the bounds are ignored here. note that we
 // are assuming the new bounds do not make the fixed value of the variable
 // unfeasible, as this will make the whole problem unfeasible
 // TODO: check this
 if( var->is_fixed() )
  return;

 auto vi = grb_index_of_variable( var );
 if( vi == Inf< int >() )  // the ColVariable has been removed
  return;                  // is strange, but there is nothing to do
 vi = grb_col( vi );

 switch( mod->type() ) {

  case( RowConstraintMod::eChgLHS ): {
   std::array< double , 1 > bd = { GRBMILPSolver::get_problem_lb( *var ) };
   GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , vi , bd[0] );
   break;
   }

  case( RowConstraintMod::eChgRHS ): {
   std::array< double , 1 > bd = { GRBMILPSolver::get_problem_ub( *var ) };
   GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , vi , bd[ 0 ] );
   break;
   }

  case( RowConstraintMod::eChgBTS ): {
   auto bd = GRBMILPSolver::get_problem_bounds( *var );
   GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , vi , bd[0] );
   GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , vi , bd[ 1 ] );
   break;
   }

  default:
   throw( std::invalid_argument(
              "GRBMILPSolver::bound_modification: "
              "invalid type of OneVarConstraintMod" ) );
  }
 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;
 }  // end( GRBMILPSolver::bound_modification )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::write_col_bounds( const ColVariable & var )
{
 auto vi = grb_index_of_variable( & var );
 if( vi == Inf< int >() )
  return( false );
 if( var.is_fixed() )  // the fixed value wins [see var_modification()]
  return( true );
 vi = grb_col( vi );
 auto bd = GRBMILPSolver::get_problem_bounds( var );
 GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , vi , bd[ 0 ] );
 GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , vi , bd[ 1 ] );
 f_model_dirty = true;
 return( true );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::objective_function_modification( const FunctionMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::objective_function_modification( mod );

 auto f = mod->function();
 const double w = objective_weight( f );

 // C05FunctionModLin - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto modl = memo_cast< const C05FunctionModLin * >( mod ) ) {

  if( memo_cast< const LinearFunction * >( f ) ) {
   // Linear objective function

   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
                "GRBMILPSolver: unknown type of C05FunctionModLinRngd" ) );

   std::vector< int > cidx;
   std::vector< double > delta;
   cidx.reserve( modl->vars().size() );
   delta.reserve( modl->vars().size() );

   // we exploit the delta() vector of C05FunctionModLin, giving the difference
   // between the new and the old value of the linear coefficient, to update
   // the objective values without having to recompute them: since they are
   // (potentially) a sum of terms, recomputing them would require fetching
   // back all the terms, while the delta() can just be applied to the sum.
   // Apply queued deltas even if a later Modification has already removed
   // the Variable from the live Function.
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );

    if( auto idx = grb_index_of_variable( var ) ; idx < Inf< int >() ) {
     cidx.push_back( idx );
     delta.push_back( w * modl->delta()[ i ] );
     }
   }

   std::vector< double > nval;
   get_obj_coefficients( cidx , nval );
   for( std::size_t i = 0 ; i < nval.size() ; ++i )
    nval[ i ] += delta[ i ];

   if( ! cidx.empty() ) {
    set_obj_coefficients( int( cidx.size() ) , cidx.data() , nval.data() );
    }
   return;
  }

  if( memo_cast< const DQuadFunction * >( f ) ) {
   // quadratic objective function

   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
                "GRBMILPSolver: unknown type of C05FunctionModLinRngd" ) );

   std::vector< int > cidx;
   std::vector< double > delta;
   cidx.reserve( modl->vars().size() );
   delta.reserve( modl->vars().size() );

   // see the linear case above for why the delta() vector is used, applied
   // in queue order, and get_obj_coefficients() for why the old values are
   // read in one call
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );

    if( auto col = grb_index_of_variable( var ) ; col < Inf< int >() ) {
     cidx.push_back( col );
     delta.push_back( w * modl->delta()[ i ] );
     }
   }

   std::vector< double > nval;
   get_obj_coefficients( cidx , nval );
   for( std::size_t i = 0 ; i < nval.size() ; ++i )
    nval[ i ] += delta[ i ];

   set_obj_coefficients( int( cidx.size() ) , cidx.data() , nval.data() );

   return;
   }

  // This should never happen
  throw( std::invalid_argument(
             "GRBMILPSolver: unknown type of Objective Function" ) );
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
               "GRBMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Objective Function" ) );

   constant_value += w * shift;
   return;
   }

  auto qf = memo_cast< const QuadFunction * >( f );
  auto dqf = memo_cast< const DQuadFunction * >( f );
  if( ( ! qf ) && ( ! dqf ) )
    throw( std::logic_error(
               "GRBMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Linear Objective" ) );

  // Select correct quadratic function
  auto fqf = ( qf ) ? qf : dqf;

  // In Gurobi we can directly pass the delta_coeff() value of the Modification
  // to the function GRBaddqpterms() to update the quadratic coefficient.

  if( auto modlr = memo_cast< const DQuadFunctionModRngd * >( modl ) ) {
   // we exploit the delta_coeff() vector of DQuadFunctionModRngd, giving the
   // difference between the new and the old value of both linear and
   // quadratic coefficient, to update the objective values without having
   // to recompute them: since they are (potentially) a sum of terms,
   // recomputing them would require fetching back all the terms, while the
   // delta() can just be applied to the sum
   c_Vec_p_Var * vars = & modlr->vars();
   c_v_coeff_pair * delta_coeff = & modlr->delta();

   std::vector< int > cidxs;
   std::vector< double > ldelta;
   std::vector< double > qdelta;
   cidxs.reserve( vars->size() );
   ldelta.reserve( vars->size() );
   qdelta.reserve( vars->size() );
   auto dcoeffit = delta_coeff->begin();

   // every delta is applied in queue order, also that of a Variable that a
   // later Modification still in the queue has removed from the Function:
   // its removal takes away the coefficients it has then
   for( auto v : *vars ) {
    if( auto col = grb_index_of_variable(
                               static_cast< const ColVariable * >( v ) ) ;
        col < Inf< int >() ) {
     cidxs.push_back( col );
     ldelta.push_back( w * std::get< 0 >( *dcoeffit ) );
     qdelta.push_back( w * std::get< 1 >( *dcoeffit ) );
     }
    ++dcoeffit;  // whether or not the Variable is still there
    }

   // the old linear coefficients are read in one call [see
   // get_obj_coefficients()], the quadratic ones are written in one call
   // [see add_qp_terms()]
   std::vector< double > nval;
   get_obj_coefficients( cidxs , nval );

   for( std::size_t i = 0 ; i < nval.size() ; ++i )
    nval[ i ] += ldelta[ i ];

   set_obj_coefficients( int( cidxs.size() ) , cidxs.data() , nval.data() );
   std::vector< int > qcols( cidxs );
   add_qp_terms( cidxs , qcols , qdelta );

   return;
   }
  else if( auto modls =
            memo_cast< const DQuadFunctionModSbst * >( modl ) ) {
   // we exploit the delta() vector of DQuadFunctionModSbst, giving the
   // difference between the new and the old value of both linear and
   // quadratic coefficient, to update the objective values without having
   // to recompute them: since they are (potentially) a sum of terms,
   // recomputing them would require fetching back all the terms, while the
   // delta() can just be applied to the sum
   c_Vec_p_Var * vars = & modls->vars();
   c_v_coeff_pair * delta_coeff = & modls->delta();

   std::vector< int > cidx;
   std::vector< double > ldelta;
   std::vector< double > qdelta;
   cidx.reserve( vars->size() );
   ldelta.reserve( vars->size() );
   qdelta.reserve( vars->size() );
   auto dcoeffit = delta_coeff->begin();

   // as in the case above, every delta is applied in queue order
   for( auto v : *vars ) {
    if( auto col = grb_index_of_variable(
                               static_cast< const ColVariable * >( v ) ) ;
        col < Inf< int >() ) {
     cidx.push_back( col );
     ldelta.push_back( w * std::get< 0 >( *dcoeffit ) );
     qdelta.push_back( w * std::get< 1 >( *dcoeffit ) );
     }
    ++dcoeffit;  // whether or not the Variable is still there
    }

   // see the case above: the linear coefficients are read in one call, and
   // so are the quadratic ones written
   std::vector< double > nval;
   get_obj_coefficients( cidx , nval );

   for( std::size_t i = 0 ; i < nval.size() ; ++i )
    nval[ i ] += ldelta[ i ];

   set_obj_coefficients( int( cidx.size() ) , cidx.data() , nval.data() );
   std::vector< int > qcols( cidx );
   add_qp_terms( cidx , qcols , qdelta );
   return;
   }
  else if( auto modlq = memo_cast< const QuadFunctionModSbst * >( modl ) ) {
   // we exploit the delta() vector of QuadFunctionModSbst, giving the
   // difference between the new and the old value of both linear and
   // quadratic coefficient, to update the objective values without having
   // to recompute them: since they are (potentially) a sum of terms,
   // recomputing them would require fetching back all the terms, while the
   // delta() can just be applied to the sum.
   // NOTE: in the actual version of QuadFunction, we expect to recieve one 
   // coefficient at time for each Modification.
   Subset idxs = fqf->map_index( modlq->vars() , modlq->subset() );
   c_Vec_p_Var vars = modlq->vars();
   Coefficient delta_coeff = w * modlq->delta();

   if( idxs.size() != 2 )
    throw( std::logic_error(
               "GRBMILPSolver::objective_function_modification: "
               "expected single coefficient Modification in "
               "QuadFunctionModSbst" ) );

   int idx1 =
    grb_index_of_variable( memo_cast< ColVariable * >( vars[ 0 ] ) );
   int idx2 =
    grb_index_of_variable( memo_cast< ColVariable * >( vars[ 1 ] ) );

   // Update quadratic coefficient
   add_qp_term( grb_col( idx1 ) , grb_col( idx2 ) , delta_coeff );
   return;
   }
  else
    throw( std::logic_error(
               "GRBMILPSolver: unknown type of *QuadFunctionMod*" ) );
 }

 // Fallback method - Update all costs
 // --------------------------------------------------------------------------
 // reload_objective( f );

 }  // end( GRBMILPSolver::objective_function_modification )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_linear_objective( const std::vector< double > & obj )
{
 if( obj.empty() )
  return;
 // the column j of the base is not that of GUROBI once a dynamic column
 // comes after the slack of a ranged or free row [see
 // grb_index_of_variable()]
 std::vector< int > idxs( obj.size() );
 for( int j = 0 ; j < int( obj.size() ) ; ++j )
  idxs[ j ] = grb_index_of_variable( j );
 set_obj_coefficients( int( obj.size() ) , idxs.data() , obj.data() );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_reserved_coefs( const std::vector< int > & rows ,
					const std::vector< int > & cols ,
					const std::vector< double > & vals )
{
 std::vector< int > r( rows.size() ) , c( cols.size() );
 for( std::size_t k = 0 ; k < rows.size() ; ++k ) {
  r[ k ] = grb_linear_row( rows[ k ] );
  c[ k ] = grb_col( grb_index_of_variable( cols[ k ] ) );
  }
 if( int status = GRBchgcoeffs( model , int( r.size() ) , r.data() ,
				c.data() , const_cast< double * >(
						      vals.data() ) ) )
  throw( std::runtime_error( "GRBMILPSolver::set_reserved_coefs: "
			     "GRBchgcoeffs returned with status " +
			     std::to_string( status ) ) );
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_reserved_rhs( const std::vector< int > & rows ,
				      const std::vector< double > & rhs )
{
 // a reserved row is born free, i.e., a'x + s = 0 with the free slack s of
 // make_free_row(); with a finite rhs b it is a'x <= b, the slack fixed at
 // 0, as const_modification() does with a free row that gets a side
 std::unordered_map< int , int > aux;
 for( auto i : rows )
  aux.emplace( grb_linear_row( i ) , -1 );
 for( const auto & [ row , col ] : map_rng_con_aux_var )
  if( auto it = aux.find( row ) ; it != aux.end() )
   it->second = col;

 const auto n = rows.size();
 std::vector< int > r( n ) , s( n );
 std::vector< char > sense( n );
 std::vector< double > b( n ) , lo( n ) , up( n );
 for( std::size_t k = 0 ; k < n ; ++k ) {
  r[ k ] = grb_linear_row( rows[ k ] );
  const int col = aux[ r[ k ] ];
  if( col < 0 )
   throw( std::logic_error( "GRBMILPSolver::set_reserved_rhs: a reserved "
			    "row with no slack" ) );
  s[ k ] = grb_col( col );
  const bool free = ( rhs[ k ] == Inf< double >() );
  sense[ k ] = free ? GRB_EQUAL : GRB_LESS_EQUAL;
  b[ k ] = free ? 0 : rhs[ k ];
  lo[ k ] = free ? -GRB_INFINITY : 0;
  up[ k ] = free ? GRB_INFINITY : 0;
  }
 if( GRBsetcharattrlist( model , GRB_CHAR_ATTR_SENSE , int( n ) ,
			 r.data() , sense.data() ) ||
     GRBsetdblattrlist( model , GRB_DBL_ATTR_RHS , int( n ) , r.data() ,
			b.data() ) ||
     GRBsetdblattrlist( model , GRB_DBL_ATTR_LB , int( n ) , s.data() ,
			lo.data() ) ||
     GRBsetdblattrlist( model , GRB_DBL_ATTR_UB , int( n ) , s.data() ,
			up.data() ) )
  throw( std::runtime_error( "GRBMILPSolver::set_reserved_rhs: "
			     "GRBsetattrlist failed" ) );
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_reserved_col_bounds( const std::vector< int > & cols ,
					     const std::vector< double > & lb ,
					     const std::vector< double > & ub )
{
 std::vector< int > c( cols.size() );
 for( std::size_t k = 0 ; k < cols.size() ; ++k )
  c[ k ] = grb_col( grb_index_of_variable( cols[ k ] ) );
 if( GRBsetdblattrlist( model , GRB_DBL_ATTR_LB , int( c.size() ) ,
			c.data() , const_cast< double * >( lb.data() ) ) ||
     GRBsetdblattrlist( model , GRB_DBL_ATTR_UB , int( c.size() ) ,
			c.data() , const_cast< double * >( ub.data() ) ) )
  throw( std::runtime_error( "GRBMILPSolver::set_reserved_col_bounds: "
			     "GRBsetdblattrlist failed" ) );
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_quadratic_objective( const std::vector< int > & cols ,
                                    const std::vector< double > & vals )
{
 // GUROBI adds to the quadratic terms: the change of each one is the new
 // value minus the one in the model, read with GRBgetq()
 int nqz = 0;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_NUMQNZS , & nqz );
 std::vector< int > qr( nqz ) , qc( nqz );
 std::vector< double > qv( nqz );
 if( nqz && GRBgetq( updated_model() , & nqz , qr.data() , qc.data() ,
                     qv.data() ) )
  throw( std::runtime_error( "GRBMILPSolver::set_quadratic_objective: "
                             "GRBgetq failed" ) );
 // GRBgetq() gives the columns of GUROBI, among which the slacks of the
 // ranged and free rows [see grb_index_of_variable()]
 std::vector< double > old( num_cols() , 0 );
 for( int k = 0 ; k < nqz ; ++k )
  if( qr[ k ] == qc[ k ] )
   old[ qr[ k ] ] += qv[ k ];

 std::vector< int > c;
 std::vector< double > d;
 for( std::size_t i = 0 ; i < cols.size() ; ++i ) {
  const int g = grb_index_of_variable( cols[ i ] );
  if( vals[ i ] != old[ g ] ) {
   c.push_back( g );
   d.push_back( vals[ i ] - old[ g ] );
   }
  }
 if( c.empty() )
  return;
 grb_cols( int( c.size() ) , c.data() );
 if( int status = GRBaddqpterms( model , int( c.size() ) , c.data() ,
                                 c.data() , d.data() ) )
  throw( std::runtime_error( "GRBMILPSolver::set_quadratic_objective: "
                             "GRBaddqpterms returned with status " +
                             std::to_string( status ) ) );
 f_model_dirty = true;
 f_q_changed = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_matrix_coefficients(
		       const std::vector< const FRowConstraint * > & rows ,
		       const std::vector< int > & cols ,
		       const std::vector< double > & vals )
{
 std::vector< int > r , c;
 std::vector< double > v;
 for( std::size_t i = 0 ; i < rows.size() ; ++i ) {
  const auto row = grb_index_of_linear_constraint( rows[ i ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there
   continue;
  r.push_back( row );
  c.push_back( grb_index_of_variable( cols[ i ] ) );
  v.push_back( vals[ i ] );
  }
 if( r.empty() )
  return;
 grb_cols( int( c.size() ) , c.data() );
 if( int status = GRBchgcoeffs( model , int( r.size() ) , r.data() ,
				c.data() , v.data() ) )
  throw( std::runtime_error( "GRBMILPSolver::set_matrix_coefficients: "
			     "GRBchgcoeffs returned with status " +
			     std::to_string( status ) ) );
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::constraint_function_modification( const FunctionMod *mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::constraint_function_modification( mod );
 auto lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )
  return;

 auto row = grb_index_of_linear_constraint( con );
 if( row == Inf< int >() )  // the constraint is not (yet?) there
  return;

 auto modl = memo_cast< const C05FunctionModLin * >( mod );
 if( ! modl )
  throw( std::logic_error(
             "GRBMILPSolver::constraint_function_modification: "
             "unexpected *C05FunctionModLin* from FRowConstraint" ) );

 Subset idxs;
 if( auto modlr = memo_cast< const C05FunctionModLinRngd * >( modl ) )
  idxs = lf->map_index( modl->vars() , modlr->range() );
 else
  if( auto modls = memo_cast< const C05FunctionModLinSbst * >( modl ) )
   idxs = lf->map_index( modl->vars() , modls->subset() );
  else
   throw( std::logic_error(
              "GRBMILPSolver::constraint_function_modification: "
              "unknown type of C05FunctionModLinRngd" ) );

 std::vector< double > nval( idxs.size() );
 std::vector< int > cidx( idxs.size() );
 auto nvit = nval.begin();
 auto idxit = idxs.begin();
 auto cidxit = cidx.begin();
 auto & cp = lf->get_v_var();

 for( auto v :  modl->vars() )
  if( auto idx = *(idxit++) ; idx < Inf< Index >() ) {
   *(nvit++) = cp[ idx ].second * constraints_weight( cp[ idx ].first , con );
   *(cidxit++) =
    grb_index_of_variable( static_cast< const ColVariable * >( v ) );
   }

 auto nsz = std::distance( nval.begin() , nvit );
 cidx.resize( nsz );
 nval.resize( nsz );

 std::vector< int > rows( nsz , row );
 grb_cols( int( nsz ) , cidx.data() );
 GRBchgcoeffs( model , nsz , rows.data() , cidx.data() , nval.data() );
 // GRBupdatemodel( model );

 // Fallback method - Reload all coefficients
 // --------------------------------------------------------------------------
 // reload_constraint( lf );

 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;
 }  // end( GRBMILPSolver::constraint_function_modification )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::objective_fvars_modification( const FunctionModVars *mod )
{
 // this is called in response to Variable being added to / removed from the
 // Objective; however, note that all Variable are supposed to exist at the
 // time this is called, so grb_index_of_variable() is always correct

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
             "GRBMILPSolver: this type of FunctionModVars is not handled"
				) );
 
 std::vector< int > indices;
 indices.reserve( nv );
 std::vector< double > values;
 values.reserve( nv );

 auto f = mod->function();
 const double w = objective_weight( f );
 auto nav = f->get_num_active_var();

 // while changing the coefficients, we have to be careful about the fact
 // that Modification are managed asynchronously with the model changes
 // although the added/removed Variable do exist in the internal data
 // structure of [ GRB ]MILPSolver since the Modification are managed
 // strictly in arrival order, they may no longer exist in the model;
 // more to the point, they may no longer be active in the LinearFunction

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
               "GRBMILPSolver: invalid LinearFunction addition" ) );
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

  std::vector< std::size_t > pos;

  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );

    if( auto idx = grb_index_of_variable( var ) ; idx < Inf< int >() ) {
      indices.push_back( idx );
      pos.push_back( i );
     }
   }

  if( delta ) {
   // This also flushes previous pending Gurobi writes before reading costs.
   get_obj_coefficients( indices , values );
   for( std::size_t k = 0 ; k < indices.size() ; ++k ) {
    const double oldval = values[ k ];
    const double change = w * ( *delta )[ pos[ k ] ];
    double newval = oldval + change;
    if( ! mod->added() ) {
     const double scale = std::max( { 1.0 , std::abs( oldval ) ,
                                     std::abs( change ) } );
     if( std::isfinite( newval ) &&
         ( std::abs( newval ) <= obj_removal_tol * scale ) )
      newval = 0.0;
     }
    values[ k ] = newval;
    }
   }
  else
   // Legacy removals without a delta keep the previous zeroing behaviour.
   values.assign( indices.size() , 0.0 );

  if( ! indices.empty() ) {
   set_obj_coefficients( int( indices.size() ) , indices.data() ,
                         values.data() );
   }
  return;
  }

 if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
  // Quadratic objective function modification

  // Firstly check if we are simply removing variables
  if( ! mod->added() ) {
    remove_from_objective( mod );
    return;
  }

  auto modq =
   memo_cast< const SMSpp_di_unipi_it::QuadFunctionModVarsAddd * >( mod );
  if( ! modq )
    // This should never happen
    throw( std::invalid_argument(
               "GRBMILPSolver: unexpected type of Objective Function "
               "Modification" ) );

  // we exploit the od_terms() vector of QuadFunctionModVarsAddd, giving the
  // sum between the new and the old value of the quadratic coefficient, to
  // update the objective values without having to recompute them: since
  // they are (potentially) a sum of terms, recomputing them would require
  // fetching back all the terms, while the coeff() can just be applied to
  // the sum.
  
  // the quadratic coefficients are changed in one call [see
  // add_qp_terms()]
  std::vector< int > qi , qj;
  std::vector< double > qd;
  qi.reserve( modq->od_terms().size() );
  qj.reserve( modq->od_terms().size() );
  qd.reserve( modq->od_terms().size() );
  for( auto t : modq->od_terms() ) {
    auto var1 = qf->get_active_var( std::get< 0 >( t ) );
    auto var2 = qf->get_active_var( std::get< 1 >( t ) );
    qi.push_back(
     grb_index_of_variable( memo_cast< ColVariable * >( var1 ) ) );
    qj.push_back(
     grb_index_of_variable( memo_cast< ColVariable * >( var2 ) ) );
    qd.push_back( w * std::get< 2 >( t ) );
  }
  add_qp_terms( qi , qj , qd );
  // Here we don't need any return, as we know that any QuadFunction
  // derives from a DQuadFunction
 }

 if( auto dqf = memo_cast< const DQuadFunction * >( f ) ) {
  // Separable quadratic objective function modification

  // Firstly check if we are simply removing variables
  if( ! mod->added() ) {
    remove_from_objective( mod );
    return;
  }

  auto modq =
   memo_cast< const SMSpp_di_unipi_it::DQuadFunctionModVarsAddd * >( mod );
  if( ! modq )
    // This should never happen
    throw( std::invalid_argument(
               "GRBMILPSolver: unexpected type of Objective Function "
               "Modification" ) );

  // we exploit the coeff() vector of DQuadFunctionModVarsAddd, giving the sum
  // between the new and the old value of both the linear and quadratic
  // coefficient, to update the objective values without having to recompute 
  // them: since they are (potentially) a sum of terms, recomputing them 
  // would require fetching back all the terms, while the coeff()
  // can just be applied to the sum
  
  std::vector< std::size_t > pos;

  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );

    if( auto idx = grb_index_of_variable( var ) ; idx < Inf< int >() ) {
      indices.push_back( idx );
      pos.push_back( i );
     }
   }

  // the old coefficients are read in one call [see get_obj_coefficients()],
  // and the quadratic ones are written in one call [see add_qp_terms()]
  get_obj_coefficients( indices , values );

  std::vector< double > qval( indices.size() , 0 );
  for( std::size_t k = 0 ; k < indices.size() ; ++k ) {
    auto var = static_cast< const ColVariable * >( mod->vars()[ pos[ k ] ] );
    // a Variable that the Function does not have changes nothing
    if( dqf->is_active( var ) < nav ) {
      values[ k ] += w * modq->coeff()[ pos[ k ] ].first;
      qval[ k ] = w * modq->coeff()[ pos[ k ] ].second;
     }
   }

  set_obj_coefficients( int( indices.size() ) , indices.data() ,
                        values.data() );
  std::vector< int > qcols( indices );
  add_qp_terms( indices , qcols , qval );
  return;
 }

 // This should never happen
 throw( std::invalid_argument(
            "GRBMILPSolver::objective_fvars_modification: "
            "unknown type of Objective Function" ) );

 }  // end( GRBMILPSolver::objective_fvars_modification )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::remove_from_objective( const FunctionModVars * mod )
{
 // the coefficients that the other Objective give the Variable stay: those
 // of the Function of mod are taken away [see removal_deltas()], or, when
 // mod does not carry them, the coefficients are set to those of the
 // objective as it is [see objective_coefficients()], the old diagonal
 // coefficient being read from the model
 std::vector< int > indices;
 std::vector< std::array< double , 2 > > d;
 std::vector< const ColVariable * > vars;
 for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
  auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
  if( auto idx = grb_index_of_variable( var ) ; idx < Inf< int >() ) {
   indices.push_back( idx );
   d.push_back( removal_deltas( mod , i ) );
   vars.push_back( var );
   }
  }
 if( indices.empty() )
  return;

 std::vector< double > values;
 get_obj_coefficients( indices , values );
 // the quadratic changes are written in one call at the end [see
 // add_qp_terms()], hence the quadratic part read here is the one before
 // all of them; the read updates the model, after which the column of the
 // model is that of MILPSolver [see grb_col()]
 std::vector< int > qrow , qcol;
 std::vector< double > qval;
 std::vector< double > qd( indices.size() , 0 );
 bool qread = false;
 for( std::size_t j = 0 ; j < indices.size() ; ++j ) {
  if( ! ( std::isnan( d[ j ][ 0 ] ) || std::isnan( d[ j ][ 1 ] ) ) ) {
   values[ j ] += d[ j ][ 0 ];
   qd[ j ] = d[ j ][ 1 ];
   continue;
   }
  const auto c = objective_coefficients( * vars[ j ] );
  values[ j ] = c[ 0 ];
  if( ! qread ) {  // the quadratic part, read once
   qread = true;
   int nqz = 0;
   GRBgetintattr( updated_model() , GRB_INT_ATTR_NUMQNZS , & nqz );
   qrow.resize( nqz );
   qcol.resize( nqz );
   qval.resize( nqz );
   if( nqz && ( GRBgetq( updated_model() , & nqz , qrow.data() ,
			 qcol.data() , qval.data() ) != 0 ) )
    throw( std::runtime_error( "GRBMILPSolver::remove_from_objective: "
			       "error while querying quadratic "
			       "coefficients with GRBgetq" ) );
   }
  const int col = grb_col( indices[ j ] );
  double oldq = 0;
  for( std::size_t k = 0 ; k < qrow.size() ; ++k )
   if( ( qrow[ k ] == col ) && ( qcol[ k ] == col ) ) {
    oldq = qval[ k ];
    break;
    }
  qd[ j ] = c[ 1 ] - oldq;
  }
 set_obj_coefficients( int( indices.size() ) , indices.data() ,
		       values.data() );
 std::vector< int > qi( indices ) , qj( indices );
 add_qp_terms( qi , qj , qd );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::constraint_fvars_modification(
						const FunctionModVars * mod )
{
 // this is called in response to Variable being added to / removed from the
 // Constraint; however, note that all Variable are supposed to exist at the
 // time this is called, so grb_index_of_variable() is always correct

 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::constraint_fvars_modification( mod );

 auto lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 auto nv = mod->vars().size();
 if( ! nv )
  return;

 // check the modification type
 if( ( ! memo_cast< const C05FunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "GRBMILPSolver: this type of FunctionModVars is not handled"
				) );

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )  // non-FRowConstraint Mods are silently ignored
  return;

 auto cidx = grb_index_of_linear_constraint( con );
 if( cidx == Inf< int >() )
  return;

 std::vector< int > indices;
 indices.reserve( nv );
 std::vector< double > values;
 values.reserve( mod->vars().size() );
 std::vector< int > rows( nv , cidx );

 // while changing the coefficients, we have to be careful about the fact
 // that Modification are managed asynchronously with the model changes
 // although the added/removed Variable do exist in the internal data
 // structure of [ GRB ]MILPSolver since the Modification are managed
 // strictly in arrival order, they may no longer exist in the model;
 // more to the point, they may no longer be active in the LinearFunction

 // get indices and coefficients
 for( auto v : mod->vars() ) {
  auto var = static_cast< const ColVariable * >( v );
  if( auto vidx = grb_index_of_variable( var ) ; vidx < Inf< int >() ) {

   indices.push_back( vidx );
   values.push_back( mod->added() ? added_coefficient( *lf , var , con )
                                  : 0 );
   }
  }

 // update the coefficients
 grb_cols( int( indices.size() ) , indices.data() );
 GRBchgcoeffs( model , indices.size() , rows.data() , 
                indices.data() , values.data() );
 f_model_dirty = true;

 }  // end( GRBMILPSolver::constraint_fvars_modification )

/*----------------------------------------------------------------------------

void GRBMILPSolver::dynamic_modification( const BlockModAD * mod )
{
 MILPSolver::dynamic_modification( mod );
 }

----------------------------------------------------------------------------*/

void GRBMILPSolver::add_dynamic_constraint( const FRowConstraint * con )
{
 // call the method of MILPSolver to update the dictionaries (only)
 MILPSolver::add_dynamic_constraint( con );

 // a quadratic row is a quadratic constraint of GUROBI [see grb_add_qrow()],
 // unless its quadratic part is empty, which makes it a linear row
 auto lf = memo_cast< const LinearFunction * >( con->get_function() );
 std::vector< int > lind;
 std::vector< double > lval;
 if( ! lf ) {
  if( ! is_quad_function( con->get_function() ) )
   throw( std::invalid_argument(
             "GRBMILPSolver::add_dynamic_constraint: the FRowConstraint is "
             "neither linear nor quadratic" ) );
  std::map< mat_indices , double > q;
  read_quad_row( *con , lind , lval , q );
  if( ! q.empty() ) {
   const auto [ sense , rhs , rng ] = grb_quad_sides( *con );
   grb_add_qrow( numrows - 1 , lind , lval , q , sense , rhs , rng );
   return;
   }
  }

 // the auxiliary column of a ranged row is counted before the indices of
 // the row are taken, since new_col() may make the pending deletions
 // effective and so change those indices [see grb_col()]
 const bool ranged = ( ! con->is_relaxed() ) &&
                     ( con->get_lhs() > -Inf< double >() ) &&
                     ( con->get_rhs() < Inf< double >() ) &&
                     ( con->get_lhs() != con->get_rhs() );
 const int aux_idx = ranged ? new_col() : -1;

 std::vector< int > rmatind;
 std::vector< double > rmatval;
 ColumnHint hint;  // the row mostly goes along the columns
 if( lf )  // gather the row in CSR form via the shared base-class helper
  scatter_lf_to_csr( lf ,
                     [ this , & hint ]( const ColVariable * v ) {
                      const int j = index_of_variable( v , hint );
                      return( grb_col( j < Inf< int >() ?
                                       grb_index_of_variable( j ) : j ) );
                      } ,
                     rmatind , rmatval );
 else {
  rmatval = std::move( lval );
  for( auto j : lind )
   rmatind.push_back( grb_col( grb_index_of_variable( j ) ) );
  }

 // decode the (lhs, rhs) pair into Gurobi's sense-and-rhs format. The
 // four cases are: equality (lhs == rhs), one-sided "<=" (lhs == -Inf),
 // one-sided ">=" (rhs == +Inf), and ranged (both finite, lhs < rhs);
 // ranged rows take a separate GRBaddrangeconstr path that creates an
 // auxiliary slack column tracked in map_rng_con_aux_var
 auto con_lhs = con->get_lhs();
 auto con_rhs = con->get_rhs();
 double rhs , lhs , rngval;
 char sense;

 // a free row, or a relaxed one, is a'x + s = 0 with a free slack s [see
 // make_free_row()]
 if( con->is_relaxed() ||
     ( ( con_lhs == -Inf< double >() ) && ( con_rhs == Inf< double >() ) ) ) {
  GRBaddconstr( model , rmatind.size() , rmatind.data() ,
                rmatval.data() , GRB_EQUAL , 0.0 , nullptr );
  ++f_new_rows;
  f_model_dirty = true;
  make_free_row( grb_index_of_linear_constraint( con ) );
  return;
  }

 if( con_lhs == con_rhs ) {
  sense = GRB_EQUAL;
  rhs = con_rhs;
  }
 else
  if( con_lhs == -Inf< double >() ) {
   sense = GRB_LESS_EQUAL;
   rhs = con_rhs;
   }
  else
   if( con_rhs == Inf< double >() ) {
    sense = GRB_GREATER_EQUAL;
    rhs = con_lhs;
    }
   else {
    sense = 'R';
    lhs = con_lhs;
    rhs = con_rhs;
    }

 // push the row into the Gurobi model
 if( sense != 'R' )
  GRBaddconstr( model , rmatind.size() , rmatind.data() ,
                rmatval.data() , sense , rhs , nullptr );
 else {
  // record the row -> auxiliary slack column pairing; see GRBMILPSolver.h
  // for the role of map_rng_con_aux_var in ranged-row bookkeeping. The aux
  // var column is the last one, as GRBaddrangeconstr appends it, counted
  // from the model [see num_cols()] rather than derived from
  // numcols + n_ranged_con, which is fragile once the column layout has
  // been perturbed by deletions or runtime conversions
  GRBaddrangeconstr( model , rmatind.size() , rmatind.data() ,
                     rmatval.data() , lhs , rhs , nullptr );
  // the new aux var has the largest column index, so the map stays sorted
  // ascending by .second when the entry is appended at the back
  map_rng_con_aux_var.push_back( { grb_index_of_linear_constraint( con ) ,
                                   aux_idx } );
  f_aux_valid = false;
  }

 ++f_new_rows;
 f_model_dirty = true;

 }  // end( GRBMILPSolver::add_dynamic_constraint )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // collect the rows that fit the batch path (equality / one-sided
 // inequality) into a CSR-flavoured (cbeg, cind, cval, sense, rhs)
 // tuple, and route the remaining ranged rows through the single-row
 // fallback. The latter is rare in the typical MasterProblemBlock
 // master (coupling rows are equality, level rows are one-sided);
 // splitting the batch this way keeps GRBaddconstrs free of the
 // ranged-row bookkeeping while still amortising the per-row API
 // overhead of every cut-batch added via PolyhedralFunctionBlock
 std::vector< const FRowConstraint * > batch;
 std::vector< const FRowConstraint * > ranged;
 batch.reserve( cons.size() );
 for( auto * c : cons ) {
  if( ! c )
   continue;
  auto con_lhs = c->get_lhs();
  auto con_rhs = c->get_rhs();
  if( ( con_lhs != con_rhs &&
        con_lhs > -Inf< double >() && con_rhs < Inf< double >() ) ||
      c->is_relaxed() ||
      ( con_lhs == -Inf< double >() && con_rhs == Inf< double >() ) ||
      ( ! memo_cast< const LinearFunction * >( c->get_function() ) ) )
   ranged.push_back( c );
  else
   batch.push_back( c );
  }

 // ranged and free rows take the single-row path verbatim, including the
 // map_rng_con_aux_var bookkeeping that their slacks need, and so do the
 // quadratic ones
 for( auto * c : ranged )
  add_dynamic_constraint( c );

 if( batch.empty() )
  return;

 // build the CSR matrix for GRBaddconstrs. cbeg has one extra entry
 // at the end (the total nnz count) so the slicing matches the
 // GRBaddconstrs(numconstrs, numnz, cbeg, cind, cval, ...) contract
 const int n = int( batch.size() );
 std::vector< int > cbeg;
 cbeg.reserve( n );
 std::vector< int > cind;
 std::vector< double > cval;
 std::vector< char > sense;
 sense.reserve( n );
 std::vector< double > rhs;
 rhs.reserve( n );

 // the rows mostly go along the columns [see index_of_variable()]
 ColumnHint hint;
 const auto idx_of = [ this , & hint ]( const ColVariable * v ) {
                      const int j = index_of_variable( v , hint );
                      return( grb_col( j < Inf< int >() ?
                                       grb_index_of_variable( j ) : j ) );
                      };

 for( auto * c : batch ) {
  auto lf = memo_cast< const LinearFunction * >( c->get_function() );
  if( ! lf )
   throw( std::invalid_argument(
             "GRBMILPSolver::add_dynamic_constraints: "
             "the FRowConstraint is not linear" ) );
  cbeg.push_back( int( cind.size() ) );
  scatter_lf_to_csr( lf , idx_of , cind , cval );

  auto con_lhs = c->get_lhs();
  auto con_rhs = c->get_rhs();
  if( con_lhs == con_rhs ) {
   sense.push_back( GRB_EQUAL );
   rhs.push_back( con_rhs );
   }
  else
   if( con_lhs == -Inf< double >() ) {
    sense.push_back( GRB_LESS_EQUAL );
    rhs.push_back( con_rhs );
    }
   else {
    sense.push_back( GRB_GREATER_EQUAL );
    rhs.push_back( con_lhs );
    }
  }
 const int nnz = int( cind.size() );

 // the dictionaries of all the batched rows at once, in the order of the
 // CSR layout [see MILPSolver::register_dynamic_constraints()]
 register_dynamic_constraints( batch );

 const int rc = GRBaddconstrs( model , n , nnz , cbeg.data() , cind.data() ,
                               cval.data() , sense.data() , rhs.data() ,
                               nullptr );
 if( rc )
  throw( std::runtime_error(
              std::string( "GRBMILPSolver::add_dynamic_constraints: "
                           "GRBaddconstrs returned status " ) +
              std::to_string( rc ) ) );

 // GUROBI takes the new rows as soon as they are added, so the update is
 // left to the first read [see updated_model()]
 f_new_rows += n;
 f_model_dirty = true;

 }  // end( GRBMILPSolver::add_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::add_dynamic_variable( const ColVariable * var )
{
 bool was_mip = int_vars > 0;  // was a MIP before the change

 // call the method of MILPSolver to update dictionaries (and int_vars)
 MILPSolver::add_dynamic_variable( var );

 bool is_mip = int_vars > 0;  // is a MIP after the change

 // get the bounds
 auto bd = GRBMILPSolver::get_problem_bounds( *var );
 fix_bounds( *var , bd );  // a Variable may come already fixed

 char new_ctype;  // get the new variable type
 
 if( var->is_integer() && ( ! relax_int_vars ) ) {
   if( var->is_unitary() && var->is_positive() )
    new_ctype = GRB_BINARY;  // Binary
   else
    new_ctype = GRB_INTEGER;  // Integer
   }
  else
   new_ctype = GRB_CONTINUOUS;   // Continuous

 // update the GUROBI problem; the new column starts with a zero cost,
 // recorded as written since the last update, so that its coefficient can
 // be read and changed without updating the model [see
 // get_obj_coefficients()]
 new_col();
 GRBaddvar( model , 0 , nullptr , nullptr , 0.0 ,
            bd[ 0 ] , bd[ 1 ] , new_ctype , nullptr );

 }  // end( GRBMILPSolver::add_dynamic_variable )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::add_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 if( vars.empty() )
  return;

 // the dictionaries, the counters and the bounds of all the columns at once
 register_dynamic_variables( vars );

 // the columns, each born empty with a zero cost recorded as written since
 // the last update [see new_col()], all in one call
 const int k = int( vars.size() );
 std::vector< double > lbs( k ) , ubs( k );
 std::vector< char > types( k );
 for( int i = 0 ; i < k ; ++i ) {
  auto var = vars[ i ];
  auto bd = GRBMILPSolver::get_problem_bounds( *var );
  fix_bounds( *var , bd );  // a Variable may come already fixed
  lbs[ i ] = bd[ 0 ];
  ubs[ i ] = bd[ 1 ];
  if( var->is_integer() && ( ! relax_int_vars ) )
   types[ i ] = ( var->is_unitary() && var->is_positive() ) ? GRB_BINARY
                                                            : GRB_INTEGER;
  else
   types[ i ] = GRB_CONTINUOUS;
  new_col();
  }

 GRBaddvars( model , k , 0 , nullptr , nullptr , nullptr , nullptr ,
             lbs.data() , ubs.data() , types.data() , nullptr );

 }  // end( GRBMILPSolver::add_dynamic_variables )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::add_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::add_dynamic_bound( con );

 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )
  throw( std::logic_error(
             "GRBMILPSolver::add_dynamic_bound: "
             "added a bound on no Variable" ) );

 auto idx = grb_index_of_variable( var );
 if( idx == Inf< int >() )
  throw( std::logic_error(
             "GRBMILPSolver::add_dynamic_bound: "
             "added a bound on unknown Variable"
			   ) );
 idx = grb_col( idx );

 auto bd = GRBMILPSolver::get_problem_bounds( *var );

 GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , idx , bd[ 0 ] );
 GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , idx , bd[ 1 ] );
 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::remove_dynamic_constraint( const FRowConstraint * con )
{
 remove_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::remove_dynamic_constraints(
                         const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // a row or a column added since the last update is not one GUROBI can
 // delete yet [see sync_additions()]
 sync_additions();

 // the rows to delete, in the indices of MILPSolver
 std::vector< int > rows;
 rows.reserve( cons.size() );
 for( auto * con : cons ) {
  int index = index_of_dynamic_constraint( con );
  if( index == Inf< int >() )
   throw( std::runtime_error(
              "GRBMILPSolver::remove_dynamic_constraints: "
              "dynamic constraint not found" ) );
  rows.push_back( index );
  }
 std::sort( rows.begin() , rows.end() );
 rows.erase( std::unique( rows.begin() , rows.end() ) , rows.end() );

 // what GUROBI has of them, with the indices of the model as it is now:
 // the linear rows and the quadratic constraints [see grb_add_qrow()]
 std::vector< int > lin , qdel;
 lin.reserve( rows.size() );
 for( auto i : rows )
  if( ! is_quad_row( i ) )
   lin.push_back( grb_linear_row( i ) );
  else {
   qdel.push_back( grb_qcon[ i ] );
   if( std::binary_search( grb_qranged.begin() , grb_qranged.end() , i ) )
    qdel.push_back( grb_qcon[ i ] + 1 );
   }
 std::sort( qdel.begin() , qdel.end() );

 // the slacks of the ranged rows among them, in one pass over the map,
 // which is not sorted by .first: a row converted to ranged at runtime has
 // a low row index and its slack at the end of the columns; these are the
 // indices of the model after the update [see grb_col()]
 std::vector< int > cols;
 for( const auto & e : map_rng_con_aux_var )
  if( std::binary_search( lin.begin() , lin.end() , e.first ) )
   cols.push_back( e.second );
 std::sort( cols.begin() , cols.end() );

 // the entries of the deleted rows go, and every other row and slack moves
 // down by as many deleted ones as come before it; the order of the map,
 // by .second, is kept
 auto below = []( const std::vector< int > & v , int i ) {
  return( int( std::lower_bound( v.begin() , v.end() , i ) - v.begin() ) );
  };
 std::erase_if( map_rng_con_aux_var ,
                [ & lin ]( const std::pair< int , int > & e ) {
                 return( std::binary_search( lin.begin() , lin.end() ,
                                             e.first ) );
                 } );
 for( auto & elem : map_rng_con_aux_var ) {
  elem.first -= below( lin , elem.first );
  elem.second -= below( cols , elem.second );
  }
 f_aux_valid = false;

 // the kept basis loses the deleted rows and slacks [see basis_del()]
 basis_del( lin , true );
 basis_del( cols , false );

 if( ! cols.empty() ) {
  grb_cols( int( cols.size() ) , cols.data() );
  GRBdelvars( model , int( cols.size() ) , cols.data() );
  }
 if( ! lin.empty() )
  GRBdelconstrs( model , int( lin.size() ) , lin.data() );
 if( ! qdel.empty() )
  GRBdelqconstrs( model , int( qdel.size() ) , qdel.data() );

 /* Gurobi queues a deletion like any other change: until the model is
  * updated the row indices it accepts are still the ones before it, while
  * the dictionaries are renumbered below, so every later index-based write
  * would land off by the rows deleted before it. The rows have no
  * translation of their indices like that of the columns [see grb_col()],
  * hence the update is done here, once for all the rows of the Modification
  * that remove rows one after the other [see MILPSolver::batch_removals()],
  * and it makes effective the deletions of columns pending as well. */

 update_now();

 // the quadratic rows that are left, renumbered
 if( ! grb_qcon.empty() ) {
  std::size_t w = 0;
  for( std::size_t i = 0 , d = 0 ; i < grb_qcon.size() ; ++i ) {
   if( ( d < rows.size() ) && ( int( i ) == rows[ d ] ) ) {
    ++d;
    continue;
    }
   int q = grb_qcon[ i ];
   if( q != -1 )
    q -= below( qdel , q );
   grb_qcon[ w++ ] = q;
   }
  grb_qcon.resize( w );
  for( auto * v : { & grb_qrows , & grb_qranged } ) {
   std::size_t k = 0;
   for( auto i : *v )
    if( const int j = shifted_index( i , rows ) ; j >= 0 )
     ( *v )[ k++ ] = j;
   v->resize( k );
   }
  grb_nqcon -= int( qdel.size() );
  }

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_constraints( cons );

 }  // end( GRBMILPSolver::remove_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::remove_dynamic_variable( const ColVariable * var )
{
 remove_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::remove_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 if( vars.empty() )
  return;

 // true Gurobi columns of the variables, with the aux var columns skipped,
 // all with the indices of the model after the update [see grb_col()]
 std::vector< int > cols;
 cols.reserve( vars.size() );
 for( auto * var : vars )
  if( auto c = grb_index_of_dynamic_variable( var ) ; c < Inf< int >() )
   cols.push_back( c );
 if( cols.empty() ) {
  forget_dynamic_variables( vars );
  return;
  }
 std::sort( cols.begin() , cols.end() );
 cols.erase( std::unique( cols.begin() , cols.end() ) , cols.end() );

 // every slack moves down by as many deleted columns as come before it,
 // which keeps the map sorted by .second
 for( auto & elem : map_rng_con_aux_var )
  elem.second -= int( std::lower_bound( cols.begin() , cols.end() ,
                                        elem.second ) - cols.begin() );
 f_aux_valid = false;

 // a column added since the last update is not one GUROBI can delete yet
 // [see sync_additions()]: as grb_col() is increasing, the last column
 // tells whether any of them is
 int nv = 0;
 GRBgetintattr( model , GRB_INT_ATTR_NUMVARS , & nv );
 if( grb_col( cols.back() ) >= nv )
  update_now();

 // the kept basis loses the deleted columns, which are those of the model
 // after the update as the basis is [see basis_del()]
 basis_del( cols , false );

 // the columns of the model before the update, which GUROBI takes until
 // then; the deletion is queued, and the update left to the first read
 grb_cols( int( cols.size() ) , cols.data() );
 GRBdelvars( model , int( cols.size() ) , cols.data() );

 // the deleted columns join those pending, as d_i - i [see f_del_shift]
 std::vector< int > del( f_del_shift.size() + cols.size() );
 for( std::size_t i = 0 ; i < f_del_shift.size() ; ++i )
  f_del_shift[ i ] += int( i );
 std::merge( f_del_shift.begin() , f_del_shift.end() ,
             cols.begin() , cols.end() , del.begin() );
 for( std::size_t i = 0 ; i < del.size() ; ++i )
  del[ i ] -= int( i );
 f_del_shift = std::move( del );
 f_model_dirty = true;

 // the quadratic rows have no column of their own [see grb_add_qrow()]

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_variables( vars );

 }  // end( GRBMILPSolver::remove_dynamic_variables )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::add_columns( const std::vector< Variable * > & vars ,
                 const std::vector< const GroupModification * > & gmods )
{
 // the entries are read before anything is written, so that a group that
 // turns out not to be a plain column can still be handed back to the
 // one-by-one path [see MILPSolver::read_column_group()]
 std::vector< const FRowConstraint * > econs;
 std::vector< Index > evars;
 std::vector< double > evals;
 std::vector< double > cost;

 if( ! read_column_group( vars , gmods , econs , evars , evals , cost ) )
  return( false );

 // the columns themselves, each born empty with its bounds and its type,
 // exactly as it is when the Modification arrive one by one
 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 add_dynamic_variables( cvars );
 std::vector< int > vidx( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  vidx[ i ] = grb_index_of_variable( cvars[ i ] );

 // the entries of all the columns together, in one call
 std::vector< int > rows , cols;
 std::vector< double > vals;
 rows.reserve( econs.size() );
 cols.reserve( econs.size() );
 vals.reserve( econs.size() );

 for( Index e = 0 ; e < econs.size() ; ++e ) {
  auto row = grb_index_of_linear_constraint( econs[ e ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there, which is
   continue;                  // what the handler does with it one by one

  rows.push_back( row );
  cols.push_back( vidx[ evars[ e ] ] );
  vals.push_back( evals[ e ] );
  }

 if( ! rows.empty() ) {
  grb_cols( int( cols.size() ) , cols.data() );
  GRBchgcoeffs( model , rows.size() , rows.data() , cols.data() ,
                vals.data() );
  }

 std::vector< int > oidx;
 std::vector< double > oval;
 for( Index i = 0 ; i < vars.size() ; ++i )
  if( cost[ i ] != 0 ) {  // the column is born with a zero cost
   oidx.push_back( vidx[ i ] );
   oval.push_back( cost[ i ] );
   }

 if( ! oidx.empty() )
  set_obj_coefficients( int( oidx.size() ) , oidx.data() , oval.data() );

 f_model_dirty = true;

 return( true );

 }  // end( GRBMILPSolver::add_columns )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::remove_columns( const std::vector< Variable * > & vars ,
                                    const GroupModification * gmod )
{
 // deleting the column takes its coefficients away with it, so not one of
 // the rows it appears in is touched
 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 remove_dynamic_variables( cvars );

 return( true );

 }  // end( GRBMILPSolver::remove_columns )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::change_coefficients(
                          const std::vector< const FunctionMod * > & mods )
{
 // a group of one Modification goes the one-by-one path, which does the
 // same and pays nothing for the group: in a Lagrangian dual most groups
 // are of one Modification, and a Solver evaluating it very often would
 // pay that at every evaluation
 if( mods.size() < 2 )
  return( false );

 // nothing is written until the whole group has been read, so that a group
 // that turns out not to be a plain change of coefficients can still be
 // handed back to the one-by-one path

 // the entries of the rows, as the ( row , column , value ) triples GUROBI
 // takes in one call
 std::vector< int > rows , cols;
 std::vector< double > vals;

 // the Objective, where a change is a delta on what the column has
 std::vector< int > ocols;
 std::vector< double > odeltas;

 for( auto mod : mods ) {
  auto modl = memo_cast< const C05FunctionModLin * >( mod );
  if( ! modl )
   return( false );

  auto lf = memo_cast< const LinearFunction * >( mod->function() );
  if( ! lf )
   return( false );

  auto modlr = memo_cast< const C05FunctionModLinRngd * >( modl );
  auto modls = memo_cast< const C05FunctionModLinSbst * >( modl );
  if( ( ! modlr ) && ( ! modls ) )
   return( false );

  auto obs = lf->get_Observer();

  if( auto con = memo_cast< const FRowConstraint * >( obs ) ) {
   auto idxs = modlr ? lf->map_index( modl->vars() , modlr->range() )
                    : lf->map_index( modl->vars() , modls->subset() );
   auto row = grb_index_of_linear_constraint( con );
   if( row == Inf< int >() )  // the Constraint is not (yet?) there, which is
    continue;                 // what the handler does with it one by one

   auto & cp = lf->get_v_var();
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i )
    if( auto idx = idxs[ i ] ; idx < Inf< Index >() ) {
     auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
     rows.push_back( row );
     cols.push_back( grb_index_of_variable( var ) );
     vals.push_back( cp[ idx ].second *
                     constraints_weight( cp[ idx ].first , con ) );
     }

   continue;
   }

  if( memo_cast< const Objective * >( obs ) ) {
   // Objective deltas describe queued changes, not the live Function state;
   // they are scaled by the weight of the Objective, as one by one
   const double w = objective_weight( lf );
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
    if( auto idx = grb_index_of_variable( var ) ; idx < Inf< int >() ) {
     ocols.push_back( idx );
     odeltas.push_back( w * modl->delta()[ i ] );
     }
    }

   continue;
   }

  return( false );  // a Function of something this Solver does not have
  }

 if( ! rows.empty() ) {
  grb_cols( int( cols.size() ) , cols.data() );
  GRBchgcoeffs( model , rows.size() , rows.data() , cols.data() ,
                vals.data() );
  }

 if( ! ocols.empty() ) {
  // the old value of a column is read once for the whole group, and the
  // deltas of a column the group touches more than once are summed: the
  // result is the one the Modification give one at a time, where each of
  // them reads back what the previous one has written; the deltas are
  // sorted by column, those of a column in the order of the group, in one
  // vector rather than in a node per column
  std::vector< std::pair< int , double > > cd( ocols.size() );
  for( std::size_t i = 0 ; i < ocols.size() ; ++i )
   cd[ i ] = { ocols[ i ] , odeltas[ i ] };
  std::stable_sort( cd.begin() , cd.end() ,
                    []( const auto & a , const auto & b ) {
                     return( a.first < b.first ); } );

  std::vector< int > oidx;
  oidx.reserve( cd.size() );
  for( const auto & el : cd )
   if( oidx.empty() || ( oidx.back() != el.first ) )
    oidx.push_back( el.first );

  std::vector< double > oval;
  get_obj_coefficients( oidx , oval );
  for( std::size_t i = 0 , k = 0 ; i < cd.size() ; ++i ) {
   if( cd[ i ].first != oidx[ k ] )
    ++k;
   oval[ k ] += cd[ i ].second;
   }

  set_obj_coefficients( int( oidx.size() ) , oidx.data() , oval.data() );
  }

 f_model_dirty = true;

 return( true );

 }  // end( GRBMILPSolver::change_coefficients )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::change_bounds(
                   const std::vector< const OneVarConstraintMod * > & mods )
{
 std::vector< int > lidx , uidx;
 std::vector< double > lval , uval;

 for( auto mod : mods ) {
  auto con = static_cast< OneVarConstraint * >( mod->constraint() );
  auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
  if( ! var )  // this should never happen
   continue;   // but in case, there is nothing to do

  // a fixed Variable has its bounds used to fix it, so a change of the
  // bounds is ignored, exactly as it is one by one [see bound_modification()]
  if( var->is_fixed() )
   continue;

  auto vi = grb_index_of_variable( var );
  if( vi == Inf< int >() )  // the ColVariable has been removed
   continue;

  switch( mod->type() ) {

   case( RowConstraintMod::eChgLHS ):
    lidx.push_back( vi );
    lval.push_back( GRBMILPSolver::get_problem_lb( *var ) );
    break;

   case( RowConstraintMod::eChgRHS ):
    uidx.push_back( vi );
    uval.push_back( GRBMILPSolver::get_problem_ub( *var ) );
    break;

   case( RowConstraintMod::eChgBTS ): {
    auto bd = GRBMILPSolver::get_problem_bounds( *var );
    lidx.push_back( vi );
    lval.push_back( bd[ 0 ] );
    uidx.push_back( vi );
    uval.push_back( bd[ 1 ] );
    break;
    }

   default:  // nothing has been written yet, so the group can still be
    return( false );  // taken apart and each of them throw on its own
   }
  }

 grb_cols( int( lidx.size() ) , lidx.data() );
 grb_cols( int( uidx.size() ) , uidx.data() );

 if( ! lidx.empty() )
  GRBsetdblattrlist( model , GRB_DBL_ATTR_LB , lidx.size() , lidx.data() ,
                     lval.data() );

 if( ! uidx.empty() )
  GRBsetdblattrlist( model , GRB_DBL_ATTR_UB , uidx.size() , uidx.data() ,
                     uval.data() );

 f_model_dirty = true;

 return( true );

 }  // end( GRBMILPSolver::change_bounds )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::change_variables(
                          const std::vector< const VariableMod * > & mods )
{
 // a change of integrality is one call per column anyway, and it has to be
 // executed in the order it comes with the fixings: the batch is refused
 for( auto mod : mods )
  if( ColVariable::is_integer( mod->old_state() ) !=
      ColVariable::is_integer( mod->new_state() ) )
   return( false );

 // a column named twice keeps the last state, exactly as it does when the
 // Modification arrive one by one: GRBsetdblattrlist() is not told which
 // of two entries with the same index wins, hence it gets only one
 std::map< int , std::array< double , 2 > > bnds;

 for( auto mod : mods ) {
  // the bookkeeping of the base class is the same it does one by one
  MILPSolver::var_modification( mod );

  if( Variable::is_fixed( mod->old_state() ) ==
      Variable::is_fixed( mod->new_state() ) )
   continue;  // nothing that reaches the model

  auto var = static_cast< const ColVariable * >( mod->variable() );
  auto idx = grb_index_of_variable( var );
  if( idx == Inf< int >() )  // the Variable is not (yet) there
   continue;

  if( Variable::is_fixed( mod->new_state() ) )  // fix it at its value
   bnds[ idx ] = { var->get_value() , var->get_value() };
  else                                          // give it its bounds back
   bnds[ idx ] = GRBMILPSolver::get_problem_bounds( *var );
  }

 if( ! bnds.empty() ) {
  std::vector< int > idxs;
  std::vector< double > lval , uval;
  idxs.reserve( bnds.size() );
  lval.reserve( bnds.size() );
  uval.reserve( bnds.size() );
  for( const auto & el : bnds ) {
   idxs.push_back( el.first );
   lval.push_back( el.second[ 0 ] );
   uval.push_back( el.second[ 1 ] );
   }
  grb_cols( int( idxs.size() ) , idxs.data() );

  GRBsetdblattrlist( model , GRB_DBL_ATTR_LB , idxs.size() , idxs.data() ,
                     lval.data() );
  GRBsetdblattrlist( model , GRB_DBL_ATTR_UB , idxs.size() , idxs.data() ,
                     uval.data() );
  f_model_dirty = true;
  }

 return( true );

 }  // end( GRBMILPSolver::change_variables )

/*--------------------------------------------------------------------------*/

bool GRBMILPSolver::change_sides(
                      const std::vector< const RowConstraintMod * > & mods )
{
 std::vector< int > idxs;
 std::vector< char > senses;
 std::vector< double > rhss;

 // a row that GUROBI keeps as a ranged one carries its range in the upper
 // bound of the auxiliary column that stands for its slack [see
 // const_modification()], hence the sides of such a row are written here too
 std::vector< int > auxs;
 std::vector< double > auxubs;

 // writes what has been collected so far: the two lists of the rows and the
 // one of the slacks, each in one call
 auto flush = [ & ]() {
  if( ! idxs.empty() ) {
   GRBsetcharattrlist( model , GRB_CHAR_ATTR_SENSE , idxs.size() ,
                       idxs.data() , senses.data() );
   GRBsetdblattrlist( model , GRB_DBL_ATTR_RHS , idxs.size() , idxs.data() ,
                      rhss.data() );
   idxs.clear();
   senses.clear();
   rhss.clear();
   }

  if( ! auxs.empty() ) {
   // the slack of a free row has no lower bound, which it gets back
   std::vector< double > zeros( auxs.size() , 0.0 );
   grb_cols( int( auxs.size() ) , auxs.data() );
   GRBsetdblattrlist( model , GRB_DBL_ATTR_LB , auxs.size() , auxs.data() ,
                      zeros.data() );
   GRBsetdblattrlist( model , GRB_DBL_ATTR_UB , auxs.size() , auxs.data() ,
                      auxubs.data() );
   auxs.clear();
   auxubs.clear();
   }

  f_model_dirty = true;
  };

 for( auto mod : mods ) {
  switch( mod->type() ) {
   case( RowConstraintMod::eChgLHS ):
   case( RowConstraintMod::eChgRHS ):
   case( RowConstraintMod::eChgBTS ):
    break;
   default:  // relaxing and enforcing a Constraint is not a side, and
    return( false );  // nothing has been written yet
   }

  auto con = memo_cast< FRowConstraint * >( mod->constraint() );
  if( ! con )  // this should not happen
   return( false );

  auto index = grb_index_of_linear_constraint( con );
  if( index == Inf< int >() )  // the FRowConstraint is not (yet?) there,
   continue;                   // which is what the handler does one by one

  auto it_rng = std::find_if( map_rng_con_aux_var.begin() ,
                              map_rng_con_aux_var.end() ,
                              [ index ]( const std::pair< int , int > & el ) {
                               return( el.first == index );
                               } );
  const bool is_rng = ( it_rng != map_rng_con_aux_var.end() );

  auto con_lhs = con->get_lhs();
  auto con_rhs = con->get_rhs();
  const bool two_sided = ( con_lhs != con_rhs ) &&
                         ( con_lhs != -Inf< double >() ) &&
                         ( con_rhs != Inf< double >() );

  /* A row that has to become ranged and has no slack column yet needs one
   * created, with its coefficient in the row: that is a change of the
   * structure of the model and not of an attribute, so what has been
   * collected goes out first and that one Modification is executed on its
   * own, which keeps the order between the two. So is a row that is, or
   * stays, free [see make_free_row()]. */
  const bool free_row = con->is_relaxed() ||
                        ( ( con_lhs == -Inf< double >() ) &&
                          ( con_rhs == Inf< double >() ) );
  if( free_row || ( two_sided && ( ! is_rng ) ) ) {
   flush();
   const_modification( mod );
   continue;
   }

  idxs.push_back( index );

  if( two_sided ) {        // it stays ranged: the row is an equality and the
   senses.push_back( GRB_EQUAL );   // range lives in the slack
   rhss.push_back( con_rhs );
   auxs.push_back( it_rng->second );
   auxubs.push_back( con_rhs - con_lhs );
   continue;
   }

  if( con_lhs == con_rhs ) {
   senses.push_back( GRB_EQUAL );
   rhss.push_back( con_rhs );
   }
  else
   if( con_lhs == -Inf< double >() ) {
    senses.push_back( GRB_LESS_EQUAL );
    rhss.push_back( con_rhs );
    }
   else {
    senses.push_back( GRB_GREATER_EQUAL );
    rhss.push_back( con_lhs );
    }

  /* It was ranged and is not any more: the slack stays where it is, fixed at
   * zero, so that  a'x + s = rhs  is  a'x = rhs  again [see
   * const_modification(), which does the same]. */
  if( is_rng ) {
   auxs.push_back( it_rng->second );
   auxubs.push_back( 0.0 );
   }
  }

 flush();

 return( true );

 }  // end( GRBMILPSolver::change_sides )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::remove_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::remove_dynamic_bound( con );

 // note: this only works because remove_dynamic_constraint[ s ]() do *not*
 //       clear the removed OneVarConstraint, and therefore we can easily
 //       reconstruct which ColVariable it was about
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 int idx = grb_index_of_variable( var );
 if( idx == Inf< int >() )  // the ColVariable has been removed
  return;                   // is strange, but there is nothing to do
 idx = grb_col( idx );

 auto bd = GRBMILPSolver::get_problem_bounds( *var );

 GRBsetdblattrelement( model , GRB_DBL_ATTR_LB , idx , bd[ 0 ] );
 GRBsetdblattrelement( model , GRB_DBL_ATTR_UB , idx , bd[ 1 ] );
 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::callback( GRBmodel * model , void * cbdata ,
			     int where ) noexcept
{
 // the data of this call are the ones of this thread, until the call
 // ends, also by an exception, when those of an enclosing call are back
 struct Frame {
  CallbackFrame old;
  explicit Frame( const CallbackFrame & now ) : old( f_cb_frame ) {
   f_cb_frame = now;
   }
  ~Frame() { f_cb_frame = old; }
  } frame( CallbackFrame{ this , cbdata , where } );

 // an exception must not cross Gurobi: the first one is kept, and Gurobi
 // is told to stop by the nonzero return value
 try {
  return( guts_of_callback( model , cbdata , where ) );
  }
 catch( ... ) {
  if( ! f_cb_failed.exchange( true ) )
   f_cb_exception = std::current_exception();
  return( 1 );
  }
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::guts_of_callback( GRBmodel * model , void * cbdata ,
				     int where )
{
 // main switch: depending on where - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 
 // whether the incumbent solv and the bound bndv of Gurobi have reached a
 // cutoff; the values of Gurobi lack the constant of the objective, which
 // the cutoffs have
 const auto cutoff_reached = [ this ]( double solv , double bndv ) {
  solv += constant_value;
  bndv += constant_value;

  if( get_objsense() == 1 ) {
   // a minimization problem: solv is upper bound and bndv is lower bound
   if( solv >= 1e+75 )
    solv = Inf< double >();

   if( bndv <= - 1e+75 )
    bndv = - Inf< double >();

   return( ( bndv >= up_cut_off() ) || ( solv <= lw_cut_off() ) );
   }

  // a maximization problem: solv is lower bound and bndv is upper bound
  if( solv <= -1e+75 )
   solv = - Inf< double >();

  if( bndv >= 1e+75 )
   bndv = Inf< double >();

  return( ( solv >= up_cut_off() ) || ( bndv <= lw_cut_off() ) );
  };

 switch( where ) {
  case( GRB_CB_POLLING ): break; /* Ignore polling callback */
  case( GRB_CB_PRESOLVE ): break; /* Ignore presolve callback */
  case( GRB_CB_SIMPLEX ):
   // Currently in simplex- - - - - - - - - - - - - - - - - - - - - - - - 
   // check upper / lower bounds and in case stop ??
   break;
  case( GRB_CB_MIP ): {
   // Currently in MIP- - - - - - - - - - - - - - - - - - - - - - - -
   // check upper / lower bounds and in case stop
   double solv , bndv;
   GRBcbget( cbdata , where , GRB_CB_MIP_OBJBST , & solv );
   GRBcbget( cbdata , where , GRB_CB_MIP_OBJBND , & bndv );
   if( cutoff_reached( solv , bndv ) ) {
    f_cutoff_stop = true;
    GRBterminate( model );
    }
   break;
   }

  case( GRB_CB_MIPNODE ): {
   // MIP node callback - - - - - - - - - - - - - - - - - - - - - -
   if( ! ( CutSepPar & 3 ) )  // but we don't do user cut separation
    break;                    // nothing to do

   double depth; // find the depth of the current node
   if( GRBcbget( cbdata , where , GRB_CB_MIPNODE_NODCNT , & depth ) )
    throw( std::runtime_error(
               "GRBMILPSolver: unable to get the depth with "
               "GRB_CB_MIPNODE_NODCNT" ) );

   int status;
   GRBcbget( cbdata , where , GRB_CB_MIPNODE_STATUS , & status);
   if(status == GRB_OPTIMAL) {

    // if we are at a depth for which separation is not enabled
    if( ( ( ! depth ) && ( ! ( CutSepPar & 1 ) ) ) ||
        ( depth && ( ! ( CutSepPar & 2 ) ) ) )
     break;                    // nothing to do

    // this is a critical section where different GUROBI threads may compete
    // for access to the Block: ensure mutual exclusion
    std::unique_lock< std::mutex > cb_lock( f_callback_mutex );

    // ensure no interference from other threads (except GUROBI ones) by also
    // lock()-ing the Block
    // (both are given back also if an exception comes first)
    BlockLock lck( f_Block , f_id );
    if( ! lck )
     throw( std::runtime_error(
                "GRBMILPSolver: unable to lock the Block" ) );

    // get the solution of the relaxation: on top of the columns of the
    // Block the model has the slacks of the ranged constraints, and GUROBI
    // writes all of them, so the buffer has to be as long as the model and
    // not as the Block, and the slacks, which a column added after them
    // follows, are taken out [see grb_to_cols()]
    std::vector< double > x_grb( numcols + map_rng_con_aux_var.size() );
    if( GRBcbget( cbdata , where, GRB_CB_MIPNODE_REL , x_grb.data() ) )
     throw( std::runtime_error(
        "GRBMILPSolver: unable to get the solution with "
        "GRB_CB_MIPNODE_REL" ) );
    std::vector< double > x;
    grb_to_cols( x_grb , x );

    // write it in the Variable of the Block
    MILPSolver::write_var_solution( x );

    // now perform the user cut separation with the right Configuration
    std::vector< int > rmatbeg;
    std::vector< int > rmatind;
    std::vector< double > rmatval;
    std::vector< double > rhs;
    std::vector< char > sense;
    perform_separation( get_cfg( depth ? 1 : 0 ) ,
            rmatbeg , rmatind , rmatval , rhs , sense );
    lck.unlock();  // unlock the Block

    // critical section ends here, release the mutex
    cb_lock.unlock();

    // if any user cut was generated, add them
    if( ! rmatbeg.empty() ) {
      for( size_t c = 0 ; c < rhs.size() ; ++c ) {
        int nnz; // number of nonzero coefficients in the actual cut
        int idx = rmatbeg[ c ];
        if( c < rhs.size() - 1)
          nnz = rmatbeg[ c + 1 ] - rmatbeg[ c ]; 
        else
          nnz = rmatind.size() - rmatbeg[ c ];

        if( GRBcbcut( cbdata , nnz , & rmatind[ idx ] ,
            & rmatval[ idx ] , sense[ c ] , rhs[ c ] ) )
          throw( std::logic_error(
                     "GRBMILPSolver: problem in GRBcbcut" ) );

        }
      }
    }

   break;
   }
  case( GRB_CB_MIPSOL ): {
   // a feasible solution has been found- - - - - - - - - - - - - - - - - - -
   if( ! ( CutSepPar & 4 ) ) {  // but we don't do lazy constraint separation
    // the cutoffs are checked here as well, since a run may find its
    // solutions with no call in GRB_CB_MIP in between; the new solution,
    // whose value is objv, is not yet the incumbent
    double objv , solv , bndv;
    GRBcbget( cbdata , where , GRB_CB_MIPSOL_OBJ , & objv );
    GRBcbget( cbdata , where , GRB_CB_MIPSOL_OBJBST , & solv );
    GRBcbget( cbdata , where , GRB_CB_MIPSOL_OBJBND , & bndv );
    if( cutoff_reached( get_objsense() == 1 ? std::min( objv , solv )
                                             : std::max( objv , solv ) ,
                        bndv ) ) {
     f_cutoff_stop = true;
     GRBterminate( model );
     }
    break;
    }

   // this is a critical section where different GUROBI threads may compete
   // for access to the Block: ensure mutual exclusion
   std::unique_lock< std::mutex > cb_lock( f_callback_mutex );

   // ensure no interference from other threads (except GUROBI ones) by also
   // lock()-ing the Block
   // (both are given back also if an exception comes first)
   BlockLock lck( f_Block , f_id );
   if( ! lck )
    throw( std::runtime_error(
               "GRBMILPSolver: unable to lock the Block" ) );

   // get the feasible solution, in a buffer as long as the model: see the
   // MIPNODE case above for why the columns of the Block are not enough
   std::vector< double > x_grb( numcols + map_rng_con_aux_var.size() );
   if( GRBcbget( cbdata , where , GRB_CB_MIPSOL_SOL, x_grb.data() ) )
    throw( std::runtime_error(
       "GRBMILPSolver: unable to get the solution with "
       "GRB_CB_MIPSOL_SOL" ) );
   std::vector< double > x;
   grb_to_cols( x_grb , x );

   // write it in the Variable of the Block
   MILPSolver::write_var_solution( x );

   // now perform the lazy constraint separation with the right Configuration
   std::vector< int > rmatbeg;
   std::vector< int > rmatind;
   std::vector< double > rmatval;
   std::vector< double > rhs;
   std::vector< char > sense;
   perform_separation( get_cfg( 2 ) ,
		       rmatbeg , rmatind , rmatval , rhs , sense );
   lck.unlock();  // unlock the Block

   // critical section ends here, release the mutex
   cb_lock.unlock();

   // if any lazy constraint was generated, add them
   if( ! rmatbeg.empty() ) {
    for( size_t c = 0 ; c < rhs.size() ; ++c ) {
      int nnz; // number of nonzero coefficients in the actual lazy constraint
      int idx = rmatbeg[ c ];
      if( c < rhs.size() - 1)
        nnz = rmatbeg[ c + 1 ] - rmatbeg[ c ]; 
      else
        nnz = rmatind.size() - rmatbeg[ c ];

      if( GRBcblazy( cbdata , nnz , & rmatind[ idx ] ,
                      & rmatval[ idx ] , sense[ c ] , rhs[ c ] ) )
       throw( std::logic_error(
                  "GRBMILPSolver: problem in GRBcblazy" ) );
      }
    }
    
    break;
    }
  case( GRB_CB_MESSAGE ): break;
  case( GRB_CB_BARRIER ): break;
  case( GRB_CB_MULTIOBJ ): break;
  }  // end( main switch )- - - - - - - - - - - - - - - - - - - - - - - - - -
     // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 return( 0 );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue GRBMILPSolver::get_bestsol_callback( void ) {
  OFValue best_sol = 0;

  if( f_callback_set ) {
    // The callback is set
    if( cb_data() != nullptr ) {
      switch( cb_where() ) {
        // Call the right function based on the current status of callback
        case( GRB_CB_SIMPLEX ): 
          GRBcbget( cb_data() , cb_where() , GRB_CB_SPX_OBJVAL ,
                    & best_sol );
          break; 
        case( GRB_CB_MIP ): 
          GRBcbget( cb_data() , cb_where() , GRB_CB_MIP_OBJBST ,
                    & best_sol );
          break;
        case( GRB_CB_MIPSOL ):
          GRBcbget( cb_data() , cb_where() , GRB_CB_MIPSOL_OBJBST ,
                    & best_sol );
          break;
        case( GRB_CB_MIPNODE ):
          GRBcbget( cb_data() , cb_where() , GRB_CB_MIPNODE_OBJBST ,
                    & best_sol );
          break;

        default:
          throw( std::runtime_error(
                     "GRBMILPSolver: could not access current best "
                     "objective "
          "from callback status " + std::to_string(cb_where()) ) );
      }
    }
    else
      throw( std::runtime_error(
                 "GRBMILPSolver: could not determine current "
                 "callback data in "
        "GRBMILPSolver::get_bestsol_callback()" ) );
    }
  else
    throw( std::runtime_error(
               "GRBMILPSolver: the callback must be set to retrieve "
      "bounds of the problem during the optimization." ) );

  return( best_sol );
}

/*--------------------------------------------------------------------------*/

Solver::OFValue GRBMILPSolver::get_bestbound_callback( void ) {
  OFValue best_bnd = 0;

  if( f_callback_set ) {
    // The callback is set
    if( cb_data() != nullptr ) {
      switch( cb_where() ) {
        // Call the right function based on the current status of callback
        case( GRB_CB_MIP ): 
          GRBcbget( cb_data() , cb_where() , GRB_CB_MIP_OBJBND ,
                    & best_bnd );
          break;
        case( GRB_CB_MIPSOL ):
          GRBcbget( cb_data() , cb_where() , GRB_CB_MIPSOL_OBJBND ,
                    & best_bnd );
          break;
        case( GRB_CB_MIPNODE ):
          GRBcbget( cb_data() , cb_where() , GRB_CB_MIPNODE_OBJBND ,
                    & best_bnd );
          break;

        default:
          throw( std::runtime_error(
                     "GRBMILPSolver: could not access current best "
                     "objective "
          "bound from callback status " + std::to_string(cb_where()) ) );
      }
    }
    else
      throw( std::runtime_error(
                 "GRBMILPSolver: could not determine current "
                 "callback data in "
        "GRBMILPSolver::get_bestbound_callback()" ) );
    }
  else
    throw( std::runtime_error(
               "GRBMILPSolver: the callback must be set to retrieve "
      "bounds of the problem during the optimization." ) );

  return( best_bnd );
}

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::get_nodes( void ) const
{
 double nodecnt;
 sol_dbl_attr( GRB_DBL_ATTR_NODECOUNT , & nodecnt );
 return( nodecnt );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::get_explored_nodes( void ) const
{
 double n_nodes = 0;

 switch( sol_status ) {
  case( kUnbounded ):  
  case( kInfeasible ):
  case( kOK ):
  case( kStopIter ):
  case( kStopTime ):
    n_nodes = get_nodes();
    break;
  
  case( kUnEval ): 
  /* It is possible that during the execution of a callback we would like
   * to retrieve the number of nodes explored so far. */
    if( f_callback_set ) {
    // The callback is set
      if( cb_data() != nullptr ) {
        switch( cb_where() ) {
          // Call the right function based on the current status of callback
          case( GRB_CB_MIP ): 
            GRBcbget( cb_data() , cb_where() , GRB_CB_MIP_NODCNT ,
                      & n_nodes );
            break;
          case( GRB_CB_MIPSOL ):
            GRBcbget( cb_data() , cb_where() , GRB_CB_MIPSOL_NODCNT ,
                      & n_nodes );
            break;
          case( GRB_CB_MIPNODE ):
            GRBcbget( cb_data() , cb_where() ,
                      GRB_CB_MIPNODE_NODCNT , & n_nodes );
            break;

          default:
            n_nodes = get_nodes();
            //throw( std::runtime_error(
            //"Could not access current best objective "
            //"from callback status " + std::to_string(cb_where()) ) );
        }
      }
      else
        throw( std::runtime_error(
                 "GRBMILPSolver: could not determine current "
                 "callback data in "
          "GRBMILPSolver::get_explored_nodes()" ) );
    }
    else
      throw( std::runtime_error(
               "GRBMILPSolver: the callback must be set to retrieve "
        "number of explored nodes during the optimization." ) );
  
    break; // case( kUnEval )

  default:
    // This should never happen
    throw( std::runtime_error(
               "GRBMILPSolver: sol_status must be set to retrieve "
               "information of the problem" ) );
  }
 
 return( n_nodes );
 }

/*--------------------------------------------------------------------------*/

long GRBMILPSolver::get_left_nodes( void ) const
{
 double n_nodes = 0;

 switch( sol_status ) {
  case( kUnbounded ):  
  case( kInfeasible ):
  case( kOK ):
  case( kStopIter ):
  case( kStopTime ):
    GRBgetdblattr( updated_model() , GRB_DBL_ATTR_OPENNODECOUNT , & n_nodes );
    break;
  
  case( kUnEval ): 
  /* It is possible that during the execution of a callback we would like
   * to retrieve the number of nodes explored so far. */
    if( f_callback_set ) {
    // The callback is set
      if( cb_data() != nullptr ) {
        switch( cb_where() ) {
          // Call the right function based on the current status of callback
          case( GRB_CB_MIP ): 
            GRBcbget( cb_data() , cb_where() , GRB_CB_MIP_NODLFT ,
                      & n_nodes );
            break;

          default:
            GRBgetdblattr( updated_model() ,
                           GRB_DBL_ATTR_OPENNODECOUNT , & n_nodes );
            //throw( std::runtime_error(
            //"Could not access current best objective "
            //"from callback status " + std::to_string(cb_where()) ) );
        }
    }
    else
      throw( std::runtime_error(
                 "GRBMILPSolver: could not determine current "
                 "callback data in "
        "GRBMILPSolver::get_explored_nodes()" ) );
    }
  else
    throw( std::runtime_error(
               "GRBMILPSolver: the callback must be set to retrieve "
      "number of explored nodes during the optimization." ) );

  default:
    // This should never happen
    throw( std::runtime_error(
               "GRBMILPSolver: sol_status must be set to retrieve "
               "information of the problem" ) );
  }
 
 return( n_nodes );
 }

 /*--------------------------------------------------------------------------*/

bool GRBMILPSolver::has_feasible_sol( void )
{
 int feasible_sol = 0;
 int solcnt; // Number of solutions explored so far

 switch( sol_status ) {
  case( kUnbounded ):  
  case( kInfeasible ):
  case( kOK ):
  case( kStopIter ):
  case( kStopTime ):
   feasible_sol = is_var_feasible();
   break;
  
  case( kUnEval ): 
  /* It is possible that during the execution of a callback we would like
   * to retrieve the number of nodes explored so far. */
    if( f_callback_set ) {
    // The callback is set
      if( cb_data() != nullptr ) {
        switch( cb_where() ) {
          // Call the right function based on the current status of callback
          case( GRB_CB_SIMPLEX ):
            double priminf; // Retrieve primal infeasibility
            GRBcbget( cb_data() , cb_where() , GRB_CB_SPX_PRIMINF ,
                      & priminf );
            if( priminf > 0 )
              feasible_sol = 0;
            else
              feasible_sol = 1;
          case( GRB_CB_MIP ):
            GRBcbget( cb_data() , cb_where() , GRB_CB_MIP_SOLCNT ,
                      & solcnt );
            feasible_sol = bool( solcnt );
            break;
          case( GRB_CB_MIPSOL ):
            feasible_sol = 1; // We are currently exploring a feasible solution
            break;
          case( GRB_CB_MIPNODE ):
            GRBcbget( cb_data() , cb_where() ,
                      GRB_CB_MIPNODE_SOLCNT , & solcnt );
            feasible_sol = bool( solcnt );
            break;

          default:
            feasible_sol = is_var_feasible();
            //throw( std::runtime_error(
            //"Could not access current feasibility "
            //"from callback status " + std::to_string(cb_where()) ) );
        }
    }
    else
      throw( std::runtime_error(
                 "GRBMILPSolver: could not determine current "
                 "callback data in "
        "GRBMILPSolver::has_feasible_sol()" ) );
    }
  else
    throw( std::runtime_error(
               "GRBMILPSolver: the callback must be set to retrieve "
      "feasibility during the optimization." ) );

  default:
    // This should never happen
    throw( std::runtime_error(
               "GRBMILPSolver: sol_status must be set to retrieve "
               "information of the problem" ) );
  }
 
 return( feasible_sol );
 }

/*--------------------------------------------------------------------------*/

double GRBMILPSolver::get_runtime( void ) const
{
 double runtime = 0;
 sol_dbl_attr( GRB_DBL_ATTR_RUNTIME , &runtime );
 
 return( runtime );
 }

/*--------------------------------------------------------------------------*/

long GRBMILPSolver::get_id_node( void ) const
{
  // Here we simply use the number of explored nodes as a unique identifier 
  return( get_explored_nodes() );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::add_mip_starts( 
  std::vector< std::vector<int> > varidxs, 
  std::vector< std::vector<double> > varvalues )
{
 // Get number of starts
 int nstarts = varidxs.size();

 // Tell Gurobi how many MIP start will be provided
 GRBsetintattr( model , GRB_INT_ATTR_NUMSTART , nstarts );

 // Loop over each MIP start
 for( int i = 0; i < nstarts; ++i ) {
  // Set the number of the MIP start provided
  GRBsetintparam( GRBgetenv( model ) , GRB_INT_PAR_STARTNUMBER , i );

  // the values of the start in one call, at the GUROBI indices
  std::vector< int > idx( varidxs[ i ].size() );
  for( std::size_t j = 0 ; j < idx.size() ; ++j )
   idx[ j ] = grb_col( grb_index_of_variable( varidxs[ i ][ j ] ) );
  GRBsetdblattrlist( model , GRB_DBL_ATTR_START , int( idx.size() ) ,
                     idx.data() , varvalues[ i ].data() );
  }
 // the model has changed, GUROBI will digest it at the first read
 f_model_dirty = true;
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::perform_separation( Configuration * cfg ,
					std::vector< int > & rmatbeg ,
					std::vector< int > & rmatind ,
					std::vector< double > & rmatval ,
					std::vector< double > & rhs ,
					std::vector< char > & sense )
{
 // note: we assume the Block to have been lock()-ed already and the solution
 //       (be it from the relaxation or feasible) to have been written in the
 //       Variable of the Block
 //
 // since the Block is lock()-ed we assume that we can freely work with the
 // Modification list as no-one has a reason tochange it

 // the rows to give: those just separated and those of the pool
 std::vector< const FRowConstraint * > rows;
 separate_in_callback( cfg , rows );

 if( rows.empty() )        // nothing to give
  return;

 rmatbeg.push_back( 0 );   // first element of rmatbeg is fixed

 // add all the rows to the matrix, one by one
 for( auto con : rows ) {
  auto * lf = memo_cast< const LinearFunction * >( con->get_function() );
  if( ! lf )
   throw( std::invalid_argument(
              "GRBMILPSolver: the Constraint is not linear" ) );

  auto nzcnt = lf->get_num_active_var();
  auto sz = rmatind.size();
  rmatind.resize( sz + nzcnt );
  rmatval.resize( sz + nzcnt );

  // get the coefficients to fill the matrix
  auto iit = rmatind.begin() + sz;
  auto vit = rmatval.begin() + sz;
  for( auto & el : lf->get_v_var() ) {
   *(iit++) = grb_index_of_variable( el.first );
   *(vit++) = el.second * constraints_weight( el.first , con );
   }

  // get the bounds
  auto con_lhs = con->get_lhs();
  auto con_rhs = con->get_rhs();

  if( con_lhs == con_rhs ) {
   sense.push_back( GRB_EQUAL );
   rhs.push_back( con_rhs );
   }
  else if( con_lhs == -Inf< double >() ) {
   sense.push_back( GRB_LESS_EQUAL );
   rhs.push_back( con_rhs );
   }
  else if( con_rhs == Inf< double >() ) {
   sense.push_back( GRB_GREATER_EQUAL );
   rhs.push_back( con_lhs );
   }
  else {
   // kludge: the added constraint is ranged LHS <= lf( x ) <= RHS, but
   // GUROBI does not allow cuts to be ranged: hence, separately add
   // the two constraints lf( x ) >= LHS and lf( x ) <= RHS
   sense.push_back( GRB_GREATER_EQUAL );
   rhs.push_back( con_lhs );
   auto nsz = rmatind.size();
   rmatbeg.push_back( nsz );
   sense.push_back( GRB_LESS_EQUAL );
   rhs.push_back( con_rhs );
   rmatind.resize( nsz + nzcnt );
   std::copy( rmatind.begin() + sz , rmatind.begin() + nsz ,
                         rmatind.begin() + nsz );
   rmatval.resize( nsz + nzcnt );
   std::copy( rmatval.begin() + sz , rmatval.begin() + nsz ,
                         rmatval.begin() + nsz );
   }

  rmatbeg.push_back( rmatind.size() );

  }  // end( for each row )

 }  // end( GRBMILPSolver::perform_separation )

/*--------------------------------------------------------------------------*/

std::string GRBMILPSolver::grb_int_par_map( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ): return( GRB_DBL_PAR_NODELIMIT );
  case( intMaxSol ):  return( GRB_INT_PAR_SOLUTIONLIMIT );
  case( intLogVerb ): return( GRB_INT_PAR_LOGTOCONSOLE );
  case( intMaxThread ): return( GRB_INT_PAR_THREADS );
  }

 // GUROBI parameters
 if( ( par >= intFirstGUROBIPar ) && ( par < intLastAlgParGRBS ) ) {
  return( SMSpp_to_GUROBI_int_pars[ par - intFirstGUROBIPar ] );

  }

 return( "" );
 }

/*--------------------------------------------------------------------------*/

std::string GRBMILPSolver::grb_dbl_par_map( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ): return( GRB_DBL_PAR_TIMELIMIT );
  case( dblRelAcc ):  return( GRB_DBL_PAR_MIPGAP );
  case( dblAbsAcc ):  return( GRB_DBL_PAR_MIPGAPABS );
  case( dblRAccSol ): return( GRB_DBL_PAR_POOLGAP );
  case( dblAAccSol ): return( GRB_DBL_PAR_POOLGAPABS );
  case( dblFAccSol ): return( GRB_DBL_PAR_FEASIBILITYTOL );
  case( dblIntFeasTol ): return( GRB_DBL_PAR_INTFEASTOL );
  }

 if( ( par >= dblFirstGUROBIPar ) && ( par < dblLastAlgParGRBS ) )
  return( SMSpp_to_GUROBI_dbl_pars[ par - dblFirstGUROBIPar ] );

 return( "" );
 }

 /*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/

void GRBMILPSolver::set_par( idx_type par , int value )
{
 // intCutSepPar is now handled by MILPSolver base

 // mirror intLogVerb into MILPSolver::log_verbosity (for the LP cut
 // separation loop logging) before letting Gurobi consume it through the
 // mapping below
 if( par == intLogVerb )
  log_verbosity = value;

 if( par == intMaxIter ) { // intMaxIter is an int parameter in sms++ but a
                           // double in Gurobi
  set_par( par , (double)value );
  return;
 }

 std::string gp = grb_int_par_map( par );
 if( gp.size() > 0 ) {
  if( ! has_par( env , gp ) )
   return;
  // the environment is shared by every GRBMILPSolver, so a parameter cannot
  // be left there waiting for the model: it is remembered here and given to
  // the model when it is created [see apply_env_parameters()], and to the
  // model that exists already, whose environment is a copy of its own
  f_int_pars[ gp ] = value;
  if( model )
   GRBsetintparam( GRBgetenv( model ) , gp.c_str() , value );
  return;
  }
 //else
  //throw( std::invalid_argument( "Parameter " + int_par_idx2str(par) +
  //                              " not correctly converted in Gurobi" ) );
  

 MILPRelaxationSolver::set_par( par, value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void GRBMILPSolver::set_par( idx_type par , double value )
{
 // Solver parameters explicitly mapped in GUROBI
 switch( par ) {
  case( dblUpCutOff ): UpCutOff = value; return;
  case( dblLwCutOff ): LwCutOff = value; return;
  }

 std::string gp;
 gp = grb_dbl_par_map( par );

 if( gp.size() > 0 ) {
  if( ! has_par( env , gp ) )
   return;
  // a value out of the range of the parameter (an infinite or a negative
  // time limit, say) is taken as the nearest end of the range: GUROBI would
  // refuse it and keep the previous one
  double cur , mn , mx , dflt;
  if( ! GRBgetdblparaminfo( env , gp.data() , & cur , & mn , & mx , & dflt ) )
   value = std::clamp( value , mn , mx );
  // see the note in the int overload: it waits here and reaches the model
  f_dbl_pars[ gp ] = value;
  if( model )
   GRBsetdblparam( GRBgetenv( model ) , gp.data() , value );
  return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void GRBMILPSolver::set_par( idx_type par , std::string && value )
{
 // set the solver log to a specific file
 if( par == strLogFileName ) {
  // see the note in the int overload: it waits here and reaches the model
  f_str_pars[ GRB_STR_PAR_LOGFILE ] = value;
  if( model )
   GRBsetstrparam( GRBgetenv( model ) , GRB_STR_PAR_LOGFILE ,
                   value.c_str() );
  return;
  }

 // GUROBI parameters
 if( ( par >= strFirstGUROBIPar ) && ( par < strLastAlgParGRBS ) ) {
  std::string gurobi_par = SMSpp_to_GUROBI_str_pars[ par - strFirstGUROBIPar ];
  if( ! has_par( env , gurobi_par ) )
   return;
  // see the note in the int overload: it waits here and reaches the model
  f_str_pars[ gurobi_par ] = value;
  if( model )
   GRBsetstrparam( GRBgetenv( model ) , gurobi_par.data() , value.c_str() );
  return;
  }

 MILPRelaxationSolver::set_par( par, std::move( value ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void GRBMILPSolver::set_par( idx_type par , std::vector< int > && value )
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

void GRBMILPSolver::set_par( idx_type par ,
			     std::vector< std::string > && value )
{
 if( par == vstrConfigDBFName ) {
  auto sz = value.size();
  // delete existing Configuration with index larger than the new size
  for( Index i = sz ; i < v_ConfigDB.size() ; ++i )
   delete v_ConfigDB[ i ];
  // resize the Configuration DB: if the new size is larger than the
  // old ones, the new Configuration default to nullptr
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

Solver::idx_type GRBMILPSolver::get_num_int_par( void ) const {
 return( MILPRelaxationSolver::get_num_int_par()
	 + intLastAlgParGRBS - intLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type GRBMILPSolver::get_num_dbl_par( void ) const {
 return( MILPRelaxationSolver::get_num_dbl_par()
	 + dblLastAlgParGRBS - dblLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type GRBMILPSolver::get_num_str_par( void ) const {
 return( MILPRelaxationSolver::get_num_str_par()
	 + strLastAlgParGRBS - strLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type GRBMILPSolver::get_num_vint_par( void ) const {
 return( MILPSolver::get_num_vint_par()
	 + vintLastAlgParGRBS - vintLastAlgParMILP );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type GRBMILPSolver::get_num_vstr_par( void ) const {
 return( MILPSolver::get_num_vstr_par()
	 + vstrLastAlgParGRBS - vstrLastAlgParMILP );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::get_dflt_int_par( idx_type par ) const
{
 // intCutSepPar is now handled by MILPSolver base

 std::string gp = grb_int_par_map( par );
 if( gp.size() > 0 ) {
  int value;
  // see the note in the double overload
  if( ! GRBgetintparam( env , gp.data() , & value ) )
   return( value );
  }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double GRBMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( Inf< double >() );
  case( dblLwCutOff ): return( - Inf< double >() );
  }

 std::string gp = grb_dbl_par_map( par );
 if( gp.size() > 0 ) {
  double value;
  // only the value of a call that succeeded means anything: GUROBI leaves
  // it untouched otherwise, and using it would set the parameter to garbage
  if( ! GRBgetdblparam( env , gp.data() , & value ) )
   return( value );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & GRBMILPSolver::get_dflt_str_par( idx_type par ) const
{
 // the defaults are read the first time they are asked for, under a lock
 // so that Solver in different threads can ask for them together
 static std::mutex mutex;
 std::lock_guard< std::mutex > lock( mutex );
 static std::vector< std::string > value( strLastAlgParGRBS -
					  strFirstGUROBIPar );

 if( ( par >= strFirstGUROBIPar ) && ( par < strLastAlgParGRBS ) ) {
  auto i = par - strFirstGUROBIPar;
  if( value[ i ].empty() ) {
   value[ i ].assign( GRB_MAX_STRLEN , '\0' );
   GRBgetstrparam( env , SMSpp_to_GUROBI_str_pars[ i ].data() ,
		   value[ i ].data() );
   value[ i ].resize( std::strlen( value[ i ].c_str() ) );
   }

  return( value[ i ] );
  }

 return( MILPRelaxationSolver::get_dflt_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< int > & GRBMILPSolver::get_dflt_vint_par( idx_type par )
 const
{
 static std::vector< int > _empty;
 if( par == vintCutSepCfgInd )
  return( _empty );

 return( MILPSolver::get_dflt_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< std::string > & GRBMILPSolver::get_dflt_vstr_par(
							idx_type par ) const
{
 static std::vector< std::string > _empty;
 if( par == vstrConfigDBFName )
  return( _empty );

 return( MILPSolver::get_dflt_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int GRBMILPSolver::get_int_par( idx_type par ) const
{
 // intCutSepPar is now handled by MILPSolver base

 std::string gp = grb_int_par_map( par );
 if( gp.size() > 0 ) {
  // until the model exists the parameter only lives in the map
  if( ! model ) {
   auto it = f_int_pars.find( gp );
   if( it != f_int_pars.end() )
    return( it->second );
   }

  int value;
  // see the note in get_dflt_dbl_par()
  if( ! GRBgetintparam( model ? GRBgetenv( model ) : env , gp.data() ,
                        & value ) )
   return( value );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double GRBMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( UpCutOff );
  case( dblLwCutOff ): return( LwCutOff );
  }

 std::string gp = grb_dbl_par_map( par );
 if( gp.size() > 0 ) {
  // until the model exists the parameter only lives in the map
  if( ! model ) {
   auto it = f_dbl_pars.find( gp );
   if( it != f_dbl_pars.end() )
    return( it->second );
   }

  double value;
  // see the note in get_dflt_dbl_par()
  if( ! GRBgetdblparam( model ? GRBgetenv( model ) : env , gp.data() ,
                        & value ) )
   return( value );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & GRBMILPSolver::get_str_par( idx_type par ) const
{
 static thread_local std::string value;

 if( ( par >= strFirstGUROBIPar ) && ( par < strLastAlgParGRBS ) ) {
  std::string gurobi_par = SMSpp_to_GUROBI_str_pars[ par - strFirstGUROBIPar ];

  // until the model exists the parameter only lives in the map
  if( ! model ) {
   auto it = f_str_pars.find( gurobi_par );
   if( it != f_str_pars.end() ) {
    value = it->second;
    return( value );
    }
   }

  value.reserve( 512 );
  GRBgetstrparam( model ? GRBgetenv( model ) : env , gurobi_par.data() ,
                  value.data() );
  return( value );
  }

 return( MILPRelaxationSolver::get_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::vector< int > & GRBMILPSolver::get_vint_par( idx_type par ) const
{
 if( par == vintCutSepCfgInd )
  return( CutSepCfgInd );

 return( MILPSolver::get_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::vector< std::string > & GRBMILPSolver::get_vstr_par( idx_type par )
 const
{
 if( par == vstrConfigDBFName )
  return( ConfigDBFName );

 return( MILPSolver::get_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type GRBMILPSolver::int_par_str2idx(
					     const std::string & name ) const
{
 // intCutSepPar is now handled by MILPSolver::int_par_str2idx()

 /* In GRBMILPSolver::*_par_str2idx() methods we check with MILPSolver first */

 idx_type idx = MILPRelaxationSolver::int_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // GUROBI parameters
 std::string gurobi_par = name;
 auto array_pos = std::find( SMSpp_to_GUROBI_int_pars.begin() ,
                        SMSpp_to_GUROBI_int_pars.end() ,
                        gurobi_par);

 if( array_pos != SMSpp_to_GUROBI_int_pars.end() ) {
  int pos = std::distance( SMSpp_to_GUROBI_int_pars.begin(), array_pos );
  auto idx_par = GUROBI_to_SMSpp_int_pars[ pos ].second;
  return( idx_par );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & GRBMILPSolver::int_par_idx2str( idx_type idx ) const
{
 // intCutSepPar is now handled by MILPSolver::int_par_idx2str() (via the
 // fall-through at the end of this method)

 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;
 par_name.reserve( 512 );

 if( ( idx >= intFirstGUROBIPar ) && ( idx < intLastAlgParGRBS ) ) {
  par_name = SMSpp_to_GUROBI_int_pars[ idx - intFirstGUROBIPar ];
  return( par_name );
  }

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type GRBMILPSolver::dbl_par_str2idx( const std::string & name )
 const
{
 /* In GRBMILPSolver::*_par_str2idx() methods we check with MILPSolver first */

 idx_type idx = MILPRelaxationSolver::dbl_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // GUROBI parameters
 std::string gurobi_par = name;
 auto array_pos = std::find( SMSpp_to_GUROBI_dbl_pars.begin() ,
                        SMSpp_to_GUROBI_dbl_pars.end() ,
                        gurobi_par);

 if( array_pos != SMSpp_to_GUROBI_dbl_pars.end() ) {
  int pos = std::distance( SMSpp_to_GUROBI_dbl_pars.begin(), array_pos );
  auto idx_par = GUROBI_to_SMSpp_dbl_pars[ pos ].second;
  return( idx_par );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & GRBMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;
 par_name.reserve( 512 );

 if( ( idx >= dblFirstGUROBIPar ) && ( idx < dblLastAlgParGRBS ) ) {
  par_name = SMSpp_to_GUROBI_dbl_pars[ idx - dblFirstGUROBIPar ];
  return( par_name );
  }

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type GRBMILPSolver::str_par_str2idx( const std::string & name )
 const
{
 /* In GRBMILPSolver::*_par_str2idx() methods we check with MILPSolver first */

 idx_type idx = MILPRelaxationSolver::str_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // GUROBI parameters
 std::string gurobi_par = name;
 auto array_pos = std::find( SMSpp_to_GUROBI_str_pars.begin() ,
                        SMSpp_to_GUROBI_str_pars.end() ,
                        gurobi_par);

 if( array_pos != SMSpp_to_GUROBI_str_pars.end() ) {
  int pos = std::distance( SMSpp_to_GUROBI_str_pars.begin(), array_pos );
  auto idx_par = GUROBI_to_SMSpp_str_pars[ pos ].second;
  return( idx_par );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & GRBMILPSolver::str_par_idx2str( idx_type idx ) const
{
 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;
 par_name.reserve( 512 );

 if( ( idx >= strFirstGUROBIPar ) && ( idx < strLastAlgParGRBS ) ) {
  par_name = SMSpp_to_GUROBI_str_pars[ idx - strFirstGUROBIPar ];
  return( par_name );
  }

 return( MILPRelaxationSolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type GRBMILPSolver::vint_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vintCutSepCfgInd" )
  return( vintCutSepCfgInd );

 return( MILPSolver::vint_par_str2idx( name ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & GRBMILPSolver::vint_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vintCutSepCfgInd";
 if( idx == vintCutSepCfgInd )
  return( _pars );

 return( MILPSolver::vint_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type GRBMILPSolver::vstr_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vstrConfigDBFName" )
  return( vstrConfigDBFName );

 return( MILPSolver::vstr_par_str2idx( name ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & GRBMILPSolver::vstr_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vstrConfigDBFName";
 if( idx == vstrConfigDBFName )
  return( _pars );

 return( MILPSolver::vstr_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

#ifdef MILPSolver_DEBUG

void GRBMILPSolver::check_status( void )
{
 int grb_nvars;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_NUMVARS , &grb_nvars );
 int exp_nvars = numcols + int( map_rng_con_aux_var.size() );
 if( exp_nvars != grb_nvars )
  DEBUG_LOG( "total number of expected variable is " << exp_nvars 
             << " but GRB_INT_ATTR_NUMVARS returns " << grb_nvars
             << std::endl );

 // Number of linear constraints in Gurobi
 int grb_nconstrlin;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_NUMCONSTRS , &grb_nconstrlin );

 // the quadratic rows have no linear row [see grb_add_qrow()]
 int exp_nconstrlin = numrows - int( grb_qrows.size() );
 if( exp_nconstrlin != grb_nconstrlin  )
  DEBUG_LOG( "total number of expected linear constraint is " << exp_nconstrlin
       <<  " but GRB_INT_ATTR_NUMCONSTRS returns " << grb_nconstrlin
       << std::endl );

 // Number of quadratic constraints in Gurobi
 int grb_nconstrquad;
 GRBgetintattr( updated_model() ,
                GRB_INT_ATTR_NUMQCONSTRS , &grb_nconstrquad );

 if( grb_nqcon != grb_nconstrquad  )
  DEBUG_LOG( "total number of expected quadratic constraint is " << grb_nqcon
       <<  " but GRB_INT_ATTR_NUMQCONSTRS returns " << grb_nconstrquad
       << std::endl );

 int nbin , nint;
 GRBgetintattr( updated_model() , GRB_INT_ATTR_NUMINTVARS , &nint );
 GRBgetintattr( updated_model() , GRB_INT_ATTR_NUMBINVARS , &nbin );
 if( int_vars != nint + nbin )
  DEBUG_LOG( "int_vars is " << int_vars << " but GUROBI has actually "
	     << nint + nbin << " integer variables" << std::endl );

 MILPSolver::check_status();
 }

#endif

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE METHODS OF THE CLASS ------------------------*/
/*----------------------------------------------------------------------------

void CPXMILPSolver::reload_constraint( const LinearFunction * lf )
{
 // note: this is called in response to a FunctionMod, which means that
 // while the coefficients of the LinearFunction change, their number do
 // not; hence the set of nonzeros does not change. thus, IF WE WERE SURE
 // THAT NO Variable HAVE BEEN REMOVED TO THE CONSTRAINT, this would be
 // simple because we would just have to look at the Variable that are
 // currently active. unfortunately, this is not true because Modification
 // are managed asynchronously with the model changes, and therefore it is
 // possible that some Variable that are in the Constraint for CPXMILPSolver
 // (have a nonzero coefficient) may no longer be in the LinearFunction.
 // this may lead to some coefficients to mistakenly remain nonzero after
 // the call
 //
 // however, if this is the case then there is a Modification in the queue
 // following the one that caused this call where the Variable are removed
 // from the LinearFunction. during the management of that Modification the
 // erroneous nonzero coefficients will be zeroed
 
 auto nv = lf->get_num_active_var();
 if( ! nv )  // but this was an empty Constraint (?)
  return;    // so nothing changes

 if( nv > Index( numcols ) )  // check if some variables have been defined
  nv = numcols;               // that have not yet been added to the matrix

 std::vector< double > vals;
 vals.reserve( nv );
 std::vector< int > cols;
 cols.reserve( nv );
 auto row = grb_index_of_linear_constraint(
                static_cast< const FRowConstraint * >( lf->get_Observer() ) );
 if( row == Inf< int >() )  // the constraint is not (yet?) there
  return;

 std::vector< int > rows( nv , row );

 for( auto & var : lf->get_v_var() )
  if( auto idx = grb_index_of_variable( var.first ) ; idx < Inf< int >() ) {
   cols.push_back( idx );
   vals.push_back( var.second * constraints_weight( var.first ,
    static_cast< const FRowConstraint * >( lf->get_Observer() ) ) );
   }

 CPXchgcoeflist( env , lp , cols.size() , rows.data() , cols.data() ,
		 vals.data() );
 }

------------------------------------------------------------------------------

void CPXMILPSolver::reload_objective( Function * f )
{
 // note: this is called in response to a FunctionMod, which means that
 // while the coefficients of the LinearFunction change, their number do
 // not; hence the set of nonzeros does not change. thus, IF WE WERE SURE
 // THAT NO Variable HAVE BEEN REMOVED TO THE CONSTRAINT, this would be
 // simple because we would just have to look at the Variable that are
 // currently active. unfortunately, this is not true because Modification
 // are managed asynchronously with the model changes, and therefore it is
 // possible that some Variable that are in the Objective for CPXMILPSolver
 // (have a nonzero coefficient) may no longer be in the LinearFunction.
 // this may lead to some coefficients to mistakenly remain nonzero after
 // the call
 //
 // however, if this is the case then there is a Modification in the queue
 // following the one that caused this call where the Variable are removed
 // from the LinearFunction. during the management of that Modification the
 // erroneous nonzero coefficients will be zeroed

 auto nv = f->get_num_active_var();
 if( ! nv )  // but this was an empty Objective (?)
  return;    // so nothing changes

 if( nv > Index( numcols ) )  // check if some variables have been defined
  nv = numcols;               // that have not yet been added to the matrix

 std::vector< int > indices;
 indices.reserve( nv );
 std::vector< double > values;
 values.reserve( nv );

 if( auto lf = memo_cast< const LinearFunction * >( f ) ) {
  for( auto & el : lf->get_v_var() )
   if( auto idx = index_of_variable( el.first ) ; idx < Inf< int >() ) {
    indices.push_back( idx );
    values.push_back( el.second );
    }

  CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );

  update_problem_type( false );
  return;
  }

 if( auto * qf = memo_cast< const DQuadFunction * >( f ) ) {
  for( auto & el : qf->get_v_var() )
   if( auto idx = index_of_variable( std::get< 0 >( el ) ) ;
       idx < Inf< int >() ) {
    // linear coefficients can be changed all at once with CPXchgobj
    indices.push_back( idx );
    values.push_back( std::get< 1 >( el ) );
    // quadratic coefficients need be changed one at a time
    CPXchgqpcoef( env , lp , idx , idx , 2 * std::get< 2 >( el ) );
    }

  CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );
  
  update_problem_type( true );
  return;
  }

 // this should never happen
 throw( std::invalid_argument( "Unknown type of Objective Function" ) );

 }  // end( CPXMILPSolver::reload_objective )

----------------------------------------------------------------------------*/
/*
void CPXMILPSolver::update_problem_type( bool quad )
{
 // TODO: I'm not really sure if this is done automatically by CPLEX, check

 if( ! quad ) {
  switch( CPXgetprobtype( env , lp ) ) {
   case( CPXPROB_LP ):
   case( CPXPROB_MILP ):
   case( CPXPROB_FIXEDMILP ): break;
   case( CPXPROB_QP ):        CPXchgprobtype( env , lp , CPXPROB_LP );
                              break;
   case( CPXPROB_MIQP ):      CPXchgprobtype( env , lp , CPXPROB_MILP );
                              break;
   case( CPXPROB_FIXEDMIQP ): CPXchgprobtype( env , lp , CPXPROB_FIXEDMILP );
                              break;
   default:
   throw( std::runtime_error(
              "GRBMILPSolver: wrong Gurobi problem type" ) );
   }
  return;
  }

 switch( CPXgetprobtype( env , lp ) ) {
  case( CPXPROB_LP ):   CPXchgprobtype( env , lp , CPXPROB_QP ); break;
  case( CPXPROB_MILP ): CPXchgprobtype( env , lp , CPXPROB_MIQP ); break;
  case( CPXPROB_FIXEDMILP ): CPXchgprobtype( env , lp , CPXPROB_FIXEDMIQP );
                             break;
  case( CPXPROB_QP ):
  case( CPXPROB_MIQP ):
  case( CPXPROB_FIXEDMIQP ): break;
  default:
   throw( std::runtime_error(
              "GRBMILPSolver: wrong Gurobi problem type" ) );
  }
 }*/

/*--------------------------------------------------------------------------*/

Configuration * GRBMILPSolver::get_cfg( Index ci ) const
{
 if( ci >= CutSepCfgInd.size() )
  return( nullptr );
 auto dbi = CutSepCfgInd[ ci ];
 if( ( dbi < 0 ) || ( Index( dbi ) >= v_ConfigDB.size() ) )
  return( nullptr );
 return( v_ConfigDB[ dbi ] );
 }

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::grb_add_qrow( int row , const std::vector< int > & lind ,
                                  const std::vector< double > & lval ,
                                  const std::map< mat_indices , double > & q ,
                                  char sense , double rhs , double rng ,
                                  const char * name )
{
 // the columns of GUROBI of those of the problem [see grb_col()]
 const auto col = [ this ]( int j ) {
  return( grb_col( grb_index_of_variable( j ) ) );
  };

 std::vector< int > li( lind.size() );
 for( std::size_t k = 0 ; k < lind.size() ; ++k )
  li[ k ] = col( lind[ k ] );

 std::vector< int > qi , qj;
 std::vector< double > qv;
 qi.reserve( q.size() );
 qj.reserve( q.size() );
 qv.reserve( q.size() );
 for( const auto & [ jk , v ] : q ) {
  qi.push_back( col( jk.first ) );
  qj.push_back( col( jk.second ) );
  qv.push_back( v );
  }

 // a ranged row, lhs <= q x + x' Q x <= rhs, is one quadratic constraint
 // for each side, the one of lhs first
 const bool ranged = ( sense == 'R' );
 const double lo = rhs + std::min( rng , 0.0 );
 const double sd[ 2 ] = { lo , lo + std::abs( rng ) };
 const char sn[ 2 ] = { GRB_GREATER_EQUAL , GRB_LESS_EQUAL };
 for( int k = ranged ? 0 : 1 ; k < 2 ; ++k ) {
  const int rc = GRBaddqconstr( model , int( li.size() ) , li.data() ,
                                const_cast< double * >( lval.data() ) ,
                                int( qi.size() ) , qi.data() , qj.data() ,
                                qv.data() ,
                                ranged ? sn[ k ] : grb_sense( sense ) ,
                                ranged ? sd[ k ] : rhs , name );
  if( rc )
   refuse( "GRBMILPSolver::grb_add_qrow: GRBaddqconstr returned status " +
           std::to_string( rc ) + " on row " + std::to_string( row ) +
           " of sense " + std::string( 1 , sense ) );
  }

 if( int( grb_qcon.size() ) <= row )
  grb_qcon.resize( row + 1 , -1 );
 grb_qcon[ row ] = grb_nqcon;
 grb_nqcon += ranged ? 2 : 1;
 grb_qrows.insert( std::upper_bound( grb_qrows.begin() , grb_qrows.end() ,
                                     row ) , row );
 if( ranged )
  grb_qranged.insert( std::upper_bound( grb_qranged.begin() ,
                                        grb_qranged.end() , row ) , row );
 f_model_dirty = true;

 }  // end( GRBMILPSolver::grb_add_qrow )

/*--------------------------------------------------------------------------*/

std::tuple< char , double , double > GRBMILPSolver::grb_quad_sides(
                                        const FRowConstraint & con ) const
{
 // a row with lhs > rhs is a feasible equality at rhs, and compute()
 // answers kInfeasible while it stays so [see
 // MILPSolver::track_inverted_row()]; a relaxed one, or one with no finite
 // side, binds nothing
 const double l = con.get_lhs();
 const double r = con.get_rhs();
 if( con.is_relaxed() || ( ( l == -Inf< double >() ) &&
                           ( r == Inf< double >() ) ) )
  return( std::make_tuple( 'L' , double( GRB_INFINITY ) , 0.0 ) );
 if( l >= r )
  return( std::make_tuple( 'E' , r , 0.0 ) );
 if( l == -Inf< double >() )
  return( std::make_tuple( 'L' , r , 0.0 ) );
 if( r == Inf< double >() )
  return( std::make_tuple( 'G' , l , 0.0 ) );
 return( std::make_tuple( 'R' , l , r - l ) );

 }  // end( GRBMILPSolver::grb_quad_sides )

/*--------------------------------------------------------------------------*/

void GRBMILPSolver::grb_to_cols( const std::vector< double > & xg ,
                                 std::vector< double > & x ) const
{
 x.assign( numcols , 0 );
 auto it = map_rng_con_aux_var.begin();
 for( int j = 0 , k = 0 ; j < int( xg.size() ) ; ++j )
  if( ( it != map_rng_con_aux_var.end() ) && ( j == it->second ) )
   ++it;
  else
   if( k < numcols )
    x[ k++ ] = xg[ j ];

 }  // end( GRBMILPSolver::grb_to_cols )

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*--------------------- End File GRBMILPSolver.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
