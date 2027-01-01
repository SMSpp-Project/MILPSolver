/*--------------------------------------------------------------------------*/
/*------------------------ File MOSEKMILPSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the MOSEKMILPSolver class, which implements the
 * MILPSolver interface for Mixed-Integer Linear and convex Quadratic
 * Programs using the Optimizer API for C of MOSEK.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <vector>

#include <LinearFunction.h>

#include <QuadFunction.h>

#include "MOSEKMILPSolver.h"

#ifdef MILPSolver_DEBUG
 #define DEBUG_LOG( stuff ) std::cout << "[MILPSolver DEBUG] " << stuff
#else
 #define DEBUG_LOG( stuff )
#endif

#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( BOOST_PP_CAT( BOOST_PP_CAT( \
         BOOST_PP_CAT( MOSEK , MSK_VERSION_MAJOR ) , MSK_VERSION_MINOR ) , \
         MSK_VERSION_REVISION ) , _maps.h ) )

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------- FACTORY MANAGEMENT ----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( MOSEKMILPSolver );

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::static_initialization( void )
{
 SMSpp_set_usable( "MOSEKMILPSolver" , [] {
   std::lock_guard< std::mutex > lock( f_env_mutex );
   const bool made = ! f_shared_env;
   if( made && ( MSK_makeenv( & f_shared_env , nullptr ) != MSK_RES_OK ) ) {
    f_shared_env = nullptr;
    return( false );
    }

   // a license already checked out on the environment is not checked out
   // again; one that cannot be leaves the environment as it was
   if( MSK_checkoutlicense( f_shared_env , MSK_FEATURE_PTS ) == MSK_RES_OK )
    return( true );

   if( made ) {
    MSK_deleteenv( & f_shared_env );
    f_shared_env = nullptr;
    }
   return( false );
   } );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- FUNCTIONS ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

// the callback of MOSEK, which defers to the class method

MSKint32t MSKAPI MOSEKMILPSolver_callback( MSKtask_t , MSKuserhandle_t h ,
					   MSKcallbackcodee caller ,
					   const MSKrealt * douinf ,
					   const MSKint32t * intinf ,
					   const MSKint64t * )
{
 return( static_cast< MOSEKMILPSolver * >( h )->callback( caller , douinf ,
							  intinf ) );
 }

/*--------------------------------------------------------------------------*/

// the stream of MOSEK printing the log on std::cout

void MSKAPI MOSEKMILPSolver_print( MSKuserhandle_t , const char * str )
{
 std::cout << str << std::flush;
 }

/*--------------------------------------------------------------------------*/

// the text of a response code of MOSEK

std::string code_text( MSKrescodee r )
{
 std::array< char , MSK_MAX_STR_LEN > sym = {} , str = {};
 if( MSK_getcodedesc( r , sym.data() , str.data() ) != MSK_RES_OK )
  return( "MOSEK response code " + std::to_string( int( r ) ) );
 return( std::string( sym.data() ) + " (" + str.data() + ")" );
 }

/*--------------------------------------------------------------------------*/

// true if r says that the license could not be checked out

bool is_license_error( MSKrescodee r )
{
 return( ( r >= MSK_RES_ERR_LICENSE ) &&
	 ( r <= MSK_RES_ERR_LICENSE_NO_SERVER_LINE ) );
 }

/*--------------------------------------------------------------------------*/

// true if MOSEK reads the side v as an infinite one

bool is_inf( double v ) { return( std::abs( v ) >= MSK_INFINITY ); }

/*--------------------------------------------------------------------------*/

// a side as MOSEK is given it: an infinite one, which the bound key ignores
// anyway, is +- MSK_INFINITY rather than the infinity of the double

double msk_side( double v )
{
 return( std::clamp( v , - MSK_INFINITY , MSK_INFINITY ) );
 }

/*--------------------------------------------------------------------------*/

// the most entries of the Hessian given one by one with MSK_putqobjij(),
// which costs more for each entry than MSK_putqobj() does

constexpr std::size_t MaxHessianDirty = 16;

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*------------------------- THE SHARED ENVIRONMENT -------------------------*/
/*--------------------------------------------------------------------------*/

unsigned int MOSEKMILPSolver::f_env_users = 0;
MSKenv_t MOSEKMILPSolver::f_shared_env = nullptr;
std::mutex MOSEKMILPSolver::f_env_mutex;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

MOSEKMILPSolver::MOSEKMILPSolver( void ) :
 MILPRelaxationSolver() , env( nullptr ) , task( nullptr ) ,
 f_cb_bound( - Inf< double >() ) , f_cb_incumbent( Inf< double >() ) ,
 UpCutOff( Inf< double >() ) , LwCutOff( - Inf< double >() )
{
 // the environment is one for the whole process: creating it does not
 // check out the license, which the first solve does, and the license then
 // stays with the environment rather than being checked out by each task
 {
  std::lock_guard< std::mutex > lock( f_env_mutex );

  if( ! f_shared_env ) {
   auto r = MSK_makeenv( & f_shared_env , nullptr );
   if( r != MSK_RES_OK ) {
    f_shared_env = nullptr;
    throw( std::runtime_error( "MOSEKMILPSolver::MOSEKMILPSolver: "
			       "MSK_makeenv failed with " + code_text( r ) ) );
    }
   }

  env = f_shared_env;
  ++f_env_users;
  }

 auto r = MSK_maketask( env , 0 , 0 , & task );
 if( r != MSK_RES_OK ) {
  std::lock_guard< std::mutex > lock( f_env_mutex );
  if( ( --f_env_users == 0 ) && f_shared_env ) {
   MSK_deleteenv( & f_shared_env );
   f_shared_env = nullptr;
   }
  throw( std::runtime_error( "MOSEKMILPSolver::MOSEKMILPSolver: "
			     "MSK_maketask failed with " + code_text( r ) ) );
  }

 // the log is off until intLogVerb says otherwise
 MSK_putintparam( task , MSK_IPAR_LOG , 0 );
 }

/*--------------------------------------------------------------------------*/

MOSEKMILPSolver::~MOSEKMILPSolver()
{
 if( task )
  MSK_deletetask( & task );

 // the environment goes when the last of us goes
 std::lock_guard< std::mutex > lock( f_env_mutex );
 if( ( f_env_users > 0 ) && ( --f_env_users == 0 ) && f_shared_env ) {
  MSK_deleteenv( & f_shared_env );
  f_shared_env = nullptr;
  }
 env = nullptr;
 }

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( 0 );

 // the task is emptied rather than deleted, so that it keeps the parameters
 // it has been given
 MSKint32t n = 0;
 MSK_getnumvar( task , & n );
 if( n > 0 ) {
  std::vector< MSKint32t > idx( n );
  std::iota( idx.begin() , idx.end() , 0 );
  check( MSK_removevars( task , n , idx.data() ) , "clear_problem" );
  }

 MSK_getnumcon( task , & n );
 if( n > 0 ) {
  std::vector< MSKint32t > idx( n );
  std::iota( idx.begin() , idx.end() , 0 );
  check( MSK_removecons( task , n , idx.data() ) , "clear_problem" );
  }

 check( MSK_putqobj( task , 0 , nullptr , nullptr , nullptr ) ,
	"clear_problem" );

 release_all_cones();
 f_tau = -1;
 f_tau_acc = -1;
 f_tau_afe.clear();
 f_tau_supp.clear();
 f_tau_free.clear();
 f_tau_pos.clear();
 f_tau_neg = 0;
 f_tau_q.clear();
 f_tau_r = 1;

 q_hessian.clear();
 q_hessian_nnz = 0;
 f_hessian_changed = false;
 f_hessian_full = false;
 f_hessian_dirty.clear();
 f_soltype = MSK_SOL_ITR;
 }

/*--------------------------------------------------------------------------*/

std::pair< int , int > MOSEKMILPSolver::reserved_slots( void )
{
 // tau [see f_tau], after those of MILPRelaxationSolver: the support itself
 // is found once the indices are given
 const auto [ c , r ] = MILPRelaxationSolver::reserved_slots();
 f_tau_col0 = c;
 f_tau_cols = 0;
 if( ! v_cone.empty() )
  for( auto qb : v_BFS ) {
   if( is_objective_excluded( qb ) )
    continue;
   auto o = memo_cast< const FRealObjective * >( qb->get_objective() );
   if( ! o )
    continue;
   if( auto qf = memo_cast< const QuadFunction * >( o->get_function() ) ) {
    if( ! qf->get_v_var().empty() )
     f_tau_cols = 1;
    }
   else
    if( auto df = memo_cast< const DQuadFunction * >( o->get_function() ) )
     if( ! df->get_v_var().empty() )
      f_tau_cols = 1;
   if( f_tau_cols )
    break;
   }
 return( std::make_pair( c + f_tau_cols , r ) );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::load_problem( void )
{
 MILPSolver::load_problem();

 // the problems MOSEKMILPSolver does not take are refused before anything
 // reaches the task
 if( ( numquadrows > 0 ) && ( ! v_cone.empty() ) )
  refuse( "MOSEKMILPSolver::load_problem: quadratic rows together with "
	  "ConeConstraint are not supported by MOSEK, use the cone form of "
	  "the Block" );
 if( ( ! v_cone.empty() ) && ( ! ndq_objective.empty() ) )
  refuse( "MOSEKMILPSolver::load_problem: a non-diagonal quadratic "
	  "Objective together with ConeConstraint is not supported by "
	  "MOSEK" );

 // with ConeConstraint, the support of the quadratic part of the Objective:
 // the columns of the Variable of each DQuadFunction or QuadFunction, zero
 // coefficients included, so that a coefficient that becomes 0 or comes
 // back is changed in place [see f_tau]
 f_tau = -1;
 f_tau_supp.clear();
 f_tau_free.clear();
 f_tau_pos.assign( numcols , -1 );
 if( f_tau_cols > 0 )
  for( auto qb : v_BFS ) {
   if( is_objective_excluded( qb ) )
    continue;
   auto o = memo_cast< const FRealObjective * >( qb->get_objective() );
   if( ! o )
    continue;
   auto add = [ this ]( const auto * f ) {
    for( const auto & el : f->get_v_var() ) {
     const int j = index_of_variable( std::get< 0 >( el ) );
     if( ( j >= 0 ) && ( j < numcols ) && ( f_tau_pos[ j ] < 0 ) ) {
      f_tau_pos[ j ] = f_tau_supp.size();
      f_tau_supp.push_back( j );
      }
     }
    };
   if( auto qf = memo_cast< const QuadFunction * >( o->get_function() ) )
    add( qf );
   else
    if( auto df = memo_cast< const DQuadFunction * >( o->get_function() ) )
     add( df );
   }
 if( f_tau_cols > 0 )
  f_tau = first_reserved_col() + f_tau_col0;
 for( int j = 0 ; j < numcols ; ++j )
  if( ( xctype[ j ] == 'S' ) || ( xctype[ j ] == 'N' ) )
   throw( std::invalid_argument(
     "MOSEKMILPSolver::load_problem: column " + std::to_string( j ) +
     " is semi-continuous or semi-integer, which MOSEK does not support" ) );

 // the task is emptied first, its parameters staying as they are
 {
  MSKint32t n = 0;
  MSK_getnumvar( task , & n );
  if( n > 0 ) {
   std::vector< MSKint32t > idx( n );
   std::iota( idx.begin() , idx.end() , 0 );
   check( MSK_removevars( task , n , idx.data() ) , "load_problem" );
   }
  MSK_getnumcon( task , & n );
  if( n > 0 ) {
   std::vector< MSKint32t > idx( n );
   std::iota( idx.begin() , idx.end() , 0 );
   check( MSK_removecons( task , n , idx.data() ) , "load_problem" );
   }
  }

 check( MSK_putobjsense( task , objsense == -1
                                ? MSK_OBJECTIVE_SENSE_MAXIMIZE
                                : MSK_OBJECTIVE_SENSE_MINIMIZE ) ,
        "load_problem" );

 if( numrows > 0 )
  check( MSK_appendcons( task , numrows ) , "load_problem" );
 if( numcols > 0 )
  check( MSK_appendvars( task , numcols ) , "load_problem" );

 if( numcols > 0 ) {
  check( MSK_putcslice( task , 0 , numcols , objective.data() ) ,
	 "load_problem" );

  // the bounds of the columns, each with its key
  std::vector< MSKboundkeye > bk( numcols );
  std::vector< double > bl( numcols ) , bu( numcols );
  for( int j = 0 ; j < numcols ; ++j ) {
   bk[ j ] = bound_key( lb[ j ] , ub[ j ] );
   bl[ j ] = msk_side( lb[ j ] );
   bu[ j ] = msk_side( ub[ j ] );
   }
  check( MSK_putvarboundslice( task , 0 , numcols , bk.data() , bl.data() ,
			       bu.data() ) , "load_problem" );

  // the matrix as MILPSolver keeps it: by columns, or by rows if there
  // are quadratic rows
  const int nm = ( numquadrows > 0 ) ? numrows : numcols;
  std::vector< MSKint32t > ptre( nm );
  for( int j = 0 ; j < nm ; ++j )
   ptre[ j ] = matbeg[ j ] + matcnt[ j ];
  if( ! matval.empty() ) {
   if( numquadrows > 0 )
    check( MSK_putarowslice( task , 0 , numrows , matbeg.data() ,
			     ptre.data() , matind.data() , matval.data() ) ,
	   "load_problem" );
   else
    check( MSK_putacolslice( task , 0 , numcols , matbeg.data() ,
			     ptre.data() , matind.data() , matval.data() ) ,
	   "load_problem" );
   }

  // the type of the columns
  std::vector< MSKint32t > cols( numcols );
  std::iota( cols.begin() , cols.end() , 0 );
  std::vector< MSKvariabletypee > vt( numcols );
  for( int j = 0 ; j < numcols ; ++j )
   vt[ j ] = ( ( xctype[ j ] == 'B' ) || ( xctype[ j ] == 'I' ) ) ?
             MSK_VAR_TYPE_INT : MSK_VAR_TYPE_CONT;
  check( MSK_putvartypelist( task , numcols , cols.data() , vt.data() ) ,
	 "load_problem" );
  }

 // the sides of the rows, out of the sense, the right-hand side and the
 // range of MILPSolver
 if( numrows > 0 ) {
  std::vector< MSKboundkeye > bk( numrows );
  std::vector< double > bl( numrows ) , bu( numrows );
  for( int i = 0 ; i < numrows ; ++i ) {
   switch( sense[ i ] ) {
    case( 'L' ): bl[ i ] = - Inf< double >(); bu[ i ] = rhs[ i ]; break;
    case( 'G' ): bl[ i ] = rhs[ i ]; bu[ i ] = Inf< double >(); break;
    case( 'E' ): bl[ i ] = bu[ i ] = rhs[ i ]; break;
    case( 'R' ):
     if( rngval[ i ] > 0 ) {
      bl[ i ] = rhs[ i ];
      bu[ i ] = rhs[ i ] + rngval[ i ];
      }
     else {
      bl[ i ] = rhs[ i ] + rngval[ i ];
      bu[ i ] = rhs[ i ];
      }
     break;
    default:
     throw( std::invalid_argument( "MOSEKMILPSolver::load_problem: row " +
				   std::to_string( i ) + " has sense " +
				   std::string( 1 , sense[ i ] ) ) );
    }
   bk[ i ] = bound_key( bl[ i ] , bu[ i ] );
   bl[ i ] = msk_side( bl[ i ] );
   bu[ i ] = msk_side( bu[ i ] );
   }
  check( MSK_putconboundslice( task , 0 , numrows , bk.data() , bl.data() ,
			       bu.data() ) , "load_problem" );
  }

 // the quadratic part of the objective, written as the cone of tau if
 // there is a ConeConstraint
 load_tau();
 generate_qobj_hessian();
 pass_hessian();

 // the quadratic part of each quadratic row: MILPSolver has the
 // coefficient of x_i x_j once for each pair, while MOSEK takes the lower
 // triangle of Q in 1/2 x' Q x, i.e., the same coefficient off the diagonal
 // and twice it on the diagonal
 for( int i = 0 ; ( numquadrows > 0 ) && ( i < numrows ) ; ++i ) {
  if( q_part[ i ].empty() )
   continue;
  std::vector< MSKint32t > qi , qj;
  std::vector< double > qv;
  for( const auto & [ ij , v ] : q_part[ i ] ) {
   qi.push_back( std::max( ij.first , ij.second ) );
   qj.push_back( std::min( ij.first , ij.second ) );
   qv.push_back( ( ij.first == ij.second ) ? 2 * v : v );
   }
  check( MSK_putqconk( task , i , qv.size() , qi.data() , qj.data() ,
		       qv.data() ) , "load_problem" );
  }

 if( use_custom_names ) {
  for( int j = 0 ; j < numcols ; ++j )
   if( colname[ j ] )
    MSK_putvarname( task , j , colname[ j ] );
  for( int i = 0 ; i < numrows ; ++i )
   if( rowname[ i ] )
    MSK_putconname( task , i , rowname[ i ] );
  }

 // the ConeConstraint, in the ACC that the previous problem has left and
 // that clear_problem() has made free
 if( ! v_cone.empty() ) {
  std::vector< int > slots( v_cone.size() );
  std::iota( slots.begin() , slots.end() , 0 );
  add_cones( slots );
  }

 f_soltype = MSK_SOL_ITR;

 // the base representation isn't needed anymore
 MILPSolver::clear_problem( 15 );

 }  // end( MOSEKMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE MODEL -----------------------*/
/*--------------------------------------------------------------------------*/

int MOSEKMILPSolver::guts_of_compute( void )
{
 // Note: locking, process_modifications() and the LP cut separation loop
 // (when intRelaxIntVars == 2) are all handled by MILPSolver::compute().
 // This method is only responsible for the actual MOSEK call.

 f_near_primal = false;

 // the changes to the quadratic objective go to MOSEK in one go
 pass_hessian();
 scale_tau();

 // the cone of tau holds only for a convex objective, which MOSEK would
 // otherwise check [see f_tau]: one that is not is never solved as another
 if( ( f_tau >= 0 ) && ( f_tau_neg > 0 ) ) {
  if( f_log && ( log_verbosity >= 1 ) )
   *f_log << "MOSEKMILPSolver::guts_of_compute: an objective that is not "
	  << "convex, which MOSEK does not take" << std::endl;
  return( sol_status = kError );
  }

 if( ! output_file.empty() )
  write_lp( output_file );

 // the MIP path is taken only if the model has integer columns, i.e., with
 // intRelaxIntVars == 0: with 1 or 2 the integer Variable are given to MOSEK
 // as continuous ones and int_vars is 0
 const bool mip = ( int_vars > 0 );

 if( mip && ( CutSepPar & 7 ) )
  throw( std::invalid_argument(
     "MOSEKMILPSolver::guts_of_compute: MOSEK has no callback for user cuts "
     "or lazy constraints, so intCutSepPar cannot ask for separation in a "
     "MIP solve (intRelaxIntVars == 2 separates on the LP relaxation)" ) );

 // the callback is only there for the cutoffs of a MIP
 const bool cutoffs = mip && ( ( UpCutOff < Inf< double >() ) ||
			       ( LwCutOff > - Inf< double >() ) );
 if( cutoffs ) {
  f_cb_bound = - Inf< double >();
  f_cb_incumbent = Inf< double >();
  if( objsense == -1 )
   std::swap( f_cb_bound , f_cb_incumbent );
  check( MSK_putcallbackfunc( task , & MOSEKMILPSolver_callback , this ) ,
	 "guts_of_compute" );
  f_callback_set = true;
  }
 else
  if( f_callback_set ) {
   MSK_putcallbackfunc( task , nullptr , nullptr );
   f_callback_set = false;
   }

 // the simplex of an LP stops at the smaller of its iteration limit and
 // intIPMFallback, and only if it is the latter the interior point, with
 // its basis identification, takes over [see below]
 MSKint32t optimizer = MSK_OPTIMIZER_FREE , sim_limit = 0;
 bool ipm_fallback_set = false;
 if( ( ipm_fallback > 0 ) && ( ! mip ) && ( q_hessian_nnz == 0 ) ) {
  MSK_getintparam( task , MSK_IPAR_OPTIMIZER , & optimizer );
  MSK_getintparam( task , MSK_IPAR_SIM_MAX_ITERATIONS , & sim_limit );
  if( ( ( optimizer == MSK_OPTIMIZER_PRIMAL_SIMPLEX ) ||
	( optimizer == MSK_OPTIMIZER_DUAL_SIMPLEX ) ||
	( optimizer == MSK_OPTIMIZER_FREE_SIMPLEX ) ) &&
      ( ipm_fallback < sim_limit ) ) {
   MSK_putintparam( task , MSK_IPAR_SIM_MAX_ITERATIONS , ipm_fallback );
   ipm_fallback_set = true;
   }
  }

 // the pool of threads of MOSEK (that of its TBB, one for the process)
 // ends the process when it cannot create a thread or allocate its memory,
 // either from a thread of its own or by exit(): unless it is known to have
 // as many threads already, they are created and given back before MOSEK
 // does [see can_create_threads()], and if they cannot be the solve is made
 // on one thread, MSK_IPAR_NUM_THREADS being given back afterwards, also
 // when this method throws
 static std::atomic< int > pool_threads = 1;  // known to be created
 MSKint32t threads = 0;
 MSK_getintparam( task , MSK_IPAR_NUM_THREADS , & threads );
 const int wanted = ( threads > 0 ) ? int( threads ) :
  int( std::max( std::thread::hardware_concurrency() , 1u ) );
 bool one = false;
 if( wanted > pool_threads ) {
  if( can_create_threads( wanted ) ) {
   int known = pool_threads;
   while( ( known < wanted ) &&
	  ( ! pool_threads.compare_exchange_weak( known , wanted ) ) );
   }
  else
   one = true;
  }
 struct ThreadsBack {
  MSKtask_t task;
  MSKint32t threads;
  bool one;
  ~ThreadsBack() {
   if( one )
    MSK_putintparam( task , MSK_IPAR_NUM_THREADS , threads );
   }
  } threads_back{ task , threads , one };
 if( one ) {
  if( f_log && ( log_verbosity >= 1 ) )
   *f_log << "MOSEKMILPSolver::guts_of_compute: the " << wanted
	  << " threads cannot be created, the solve is made on one"
	  << std::endl;
  MSK_putintparam( task , MSK_IPAR_NUM_THREADS , 1 );
  }

 // MSK_DPAR_OPTIMIZER_MAX_TIME is dblMaxTime (none if negative), the limit
 // of the whole compute(): each optimization is given what is left of it
 // [see MILPSolver::time_left()], the parameter getting its value back
 // after
 MSKrescodee trm = MSK_RES_OK;
 const auto optimize = [ & ] {
  double own = -1;
  MSK_getdouparam( task , MSK_DPAR_OPTIMIZER_MAX_TIME , & own );
  const bool lower = ( own >= 0 ) && ( time_left( own ) < own );
  if( lower )
   MSK_putdouparam( task , MSK_DPAR_OPTIMIZER_MAX_TIME , time_left( own ) );
  PhaseTimer timer( *this , ePhaseSolve );
  const auto res = MSK_optimizetrm( task , & trm );
  if( lower )
   MSK_putdouparam( task , MSK_DPAR_OPTIMIZER_MAX_TIME , own );
  return( res );
  };
 MSKrescodee r = optimize();

 if( ipm_fallback_set ) {
  MSK_putintparam( task , MSK_IPAR_SIM_MAX_ITERATIONS , sim_limit );
  if( ( r == MSK_RES_OK ) && ( trm == MSK_RES_TRM_MAX_ITERATIONS ) ) {
   MSKint32t prim = 0 , dual = 0;
   MSK_getintinf( task , MSK_IINF_SIM_PRIMAL_ITER , & prim );
   MSK_getintinf( task , MSK_IINF_SIM_DUAL_ITER , & dual );
   elapsed_iter += long( prim ) + dual;
   MSK_putintparam( task , MSK_IPAR_OPTIMIZER , MSK_OPTIMIZER_INTPNT );
   r = optimize();
   MSK_putintparam( task , MSK_IPAR_OPTIMIZER , optimizer );
   }
  }

 // a convex objective with a singular Hessian that MOSEK refuses as not
 // convex is solved again with the diagonal shifted [see HessianShift],
 // toward positive semidefinite when minimizing and negative when
 // maximizing; the Hessian goes back to what it was at the next solve
 const auto refused = []( MSKrescodee res ) {
  return( ( res == MSK_RES_ERR_OBJ_Q_NOT_PSD ) ||
	  ( res == MSK_RES_ERR_OBJ_Q_NOT_NSD ) );
  };
 if( ( ! mip ) && refused( r ) && q_hessian_nnz ) {
  double big = 0;
  for( int j = 0 ; j < int( q_hessian.size() ) ; ++j )
   for( const auto & e : q_hessian[ j ] )
    big = std::max( big , std::abs( e.second ) );
  const double sign = ( r == MSK_RES_ERR_OBJ_Q_NOT_NSD ) ? -1 : 1;
  double shift = 0;
  for( const double rel : HessianShift ) {
   const double d = sign * rel * big - shift;
   for( int j = 0 ; j < int( q_hessian.size() ) ; ++j )
    add_to_hessian( j , j , d );
   shift += d;
   f_hessian_full = true;
   pass_hessian();
   r = optimize();
   if( ! refused( r ) )
    break;
   }
  for( int j = 0 ; j < int( q_hessian.size() ) ; ++j )
   add_to_hessian( j , j , - shift );
  f_hessian_full = true;
  }

 // the iterations of the solve: simplex and interior point ones, those of
 // the relaxations for a MIP
 if( mip ) {
  MSKint64t sim = 0 , ipm = 0;
  MSK_getlintinf( task , MSK_LIINF_MIO_SIMPLEX_ITER , & sim );
  MSK_getlintinf( task , MSK_LIINF_MIO_INTPNT_ITER , & ipm );
  elapsed_iter += long( sim + ipm );
  }
 else {
  MSKint32t prim = 0 , dual = 0 , ipm = 0;
  MSK_getintinf( task , MSK_IINF_SIM_PRIMAL_ITER , & prim );
  MSK_getintinf( task , MSK_IINF_SIM_DUAL_ITER , & dual );
  MSK_getintinf( task , MSK_IINF_INTPNT_ITER , & ipm );
  elapsed_iter += long( prim ) + dual + ipm;
  }

 // the solution to read: the integer one of a MIP, the interior point one
 // of a conic problem, i.e., one with an ACC, which only the interior point
 // solves (a basic one may be left there by a previous solve), the basic
 // one if the solve has produced one, which the simplex algorithms and the
 // basis identification after the interior point do, the interior point
 // one otherwise
 MSKbooleant def = 0;
 MSKint64t nacc = 0;
 MSK_getnumacc( task , & nacc );
 if( mip )
  f_soltype = MSK_SOL_ITG;
 else
  if( nacc > 0 )
   f_soltype = MSK_SOL_ITR;
  else
   if( ( MSK_solutiondef( task , MSK_SOL_BAS , & def ) == MSK_RES_OK ) &&
       def ) {
    MSKsolstae sta = MSK_SOL_STA_UNKNOWN;
    MSK_getsolsta( task , MSK_SOL_BAS , & sta );
    MSKbooleant itr = 0;
    MSK_solutiondef( task , MSK_SOL_ITR , & itr );
    f_soltype = ( ( sta != MSK_SOL_STA_UNKNOWN ) || ( ! itr ) ) ?
                MSK_SOL_BAS : MSK_SOL_ITR;
    }
   else
    f_soltype = MSK_SOL_ITR;

 sol_status = decode_status( r , trm );
 return( sol_status );

 }  // end( MOSEKMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

// what a status that is a failure of the run says, if the log is on, before
// it becomes kError: the caller reads a failure and not an answer about the
// model, and kError on its own tells neither which failure it was nor that
// the model is fine

static int failed( const std::string & why , bool say )
{
 if( say )
  std::cerr << "MOSEKMILPSolver::guts_of_compute: warning: MOSEK stopped on "
	    << why << ", the model was not solved" << std::endl;
 return( Solver::kError );
 }

/*--------------------------------------------------------------------------*/

int MOSEKMILPSolver::decode_status( MSKrescodee r , MSKrescodee trm )
{
 DEBUG_LOG( "MSK_optimizetrm returned " << r << ", termination " << trm
	    << std::endl );

 // an error of the call, rather than of the model: the license, which has
 // nothing to do with the model, is said out loud and is no exception, a
 // computation that may have been running for hours being not worth taking
 // down for it; a non-convex objective is a model MOSEK cannot solve; the
 // others are errors of this class or of MOSEK
 if( r != MSK_RES_OK ) {
  if( is_license_error( r ) ) {
   std::cerr << "MOSEKMILPSolver::guts_of_compute: warning: the license "
                "could not be checked out [" << code_text( r )
	     << "], the model was not solved" << std::endl;
   return( kError );
   }

  if( ( r == MSK_RES_ERR_OBJ_Q_NOT_PSD ) ||
      ( r == MSK_RES_ERR_OBJ_Q_NOT_NSD ) )
   return( failed( "an objective that is not convex [" + code_text( r ) +
		   "]" , log_verbosity > 0 ) );

  // warnings are below 1000 and are no failure
  if( r >= 1000 )
   throw( std::runtime_error( "MOSEKMILPSolver::guts_of_compute: "
			      "MSK_optimizetrm failed with " +
			      code_text( r ) ) );
  }

 MSKprostae prosta = MSK_PRO_STA_UNKNOWN;
 MSKsolstae solsta = MSK_SOL_STA_UNKNOWN;
 MSKbooleant def = 0;
 if( ( MSK_solutiondef( task , f_soltype , & def ) == MSK_RES_OK ) && def ) {
  MSK_getprosta( task , f_soltype , & prosta );
  MSK_getsolsta( task , f_soltype , & solsta );
  }

 switch( trm ) {
  case( MSK_RES_OK ): break;
  case( MSK_RES_TRM_MAX_TIME ): return( kStopTime );
  case( MSK_RES_TRM_MAX_ITERATIONS ):
  case( MSK_RES_TRM_MIO_NUM_RELAXS ):
  case( MSK_RES_TRM_MIO_NUM_BRANCHES ): return( kStopIter );
  case( MSK_RES_TRM_NUM_MAX_NUM_INT_SOLUTIONS ):
  case( MSK_RES_TRM_OBJECTIVE_RANGE ): return( kOK );
  case( MSK_RES_TRM_USER_CALLBACK ):
   // stopped by the callback at a cutoff: MILPSolver::compute() turns
   // this into kCutOff
   if( f_cutoff_stop )
    return( kError );
   return( failed( "an interruption of the callback" , log_verbosity > 0 ) );
  case( MSK_RES_TRM_STALL ):
  case( MSK_RES_TRM_NUMERICAL_PROBLEM ):
  case( MSK_RES_TRM_MAX_NUM_SETBACKS ):
   // the interior point stops on slow progress also when what it has is
   // already an answer, typically the certificate of an infeasible or of
   // an unbounded problem, which MOSEK then gives with its status: that is
   // used as it is, while a solution with no accuracy promise attached is
   // what kLowPrecision says, as is an interior point solution of unknown
   // status that is nearly primal feasible, the dual being what has not
   // converged
   switch( solsta ) {
    case( MSK_SOL_STA_OPTIMAL ):
    case( MSK_SOL_STA_INTEGER_OPTIMAL ): return( kOK );
    case( MSK_SOL_STA_PRIM_INFEAS_CER ): return( kInfeasible );
    case( MSK_SOL_STA_DUAL_INFEAS_CER ): return( kUnbounded );
    case( MSK_SOL_STA_UNKNOWN ): f_near_primal = near_primal(); break;
    default: break;
    }
   if( has_primal() )
    return( kLowPrecision );
   return( failed( code_text( trm ) , log_verbosity > 0 ) );
  default:
   return( failed( code_text( trm ) , log_verbosity > 0 ) );
  }

 switch( solsta ) {
  case( MSK_SOL_STA_OPTIMAL ):
  case( MSK_SOL_STA_INTEGER_OPTIMAL ): return( kOK );
  case( MSK_SOL_STA_PRIM_INFEAS_CER ): return( kInfeasible );
  case( MSK_SOL_STA_DUAL_INFEAS_CER ): return( kUnbounded );
  default: break;
  }

 switch( prosta ) {
  case( MSK_PRO_STA_PRIM_INFEAS ):
  case( MSK_PRO_STA_PRIM_AND_DUAL_INFEAS ): return( kInfeasible );
  case( MSK_PRO_STA_DUAL_INFEAS ):
  // as GRB_INF_OR_UNBD for GRBMILPSolver, which MOSEK only gives on a MIP
  case( MSK_PRO_STA_PRIM_INFEAS_OR_UNBOUNDED ): return( kUnbounded );
  default: break;
  }

 // a MIP whose integer solution has not been found, nor the problem
 // proved anything, has nothing to give
 if( has_primal() )
  return( kLowPrecision );

 return( failed( "solution status " + std::to_string( int( solsta ) ) +
		 ", problem status " + std::to_string( int( prosta ) ) ,
		 log_verbosity > 0 ) );

 }  // end( MOSEKMILPSolver::decode_status )

/*--------------------------------------------------------------------------*/

int MOSEKMILPSolver::callback( MSKcallbackcodee caller ,
			       const MSKrealt * douinf ,
			       const MSKint32t * intinf )
{
 if( ( int_vars == 0 ) || ( ! douinf ) || ( ! intinf ) )
  return( 0 );

 // the incumbent and the bound are in the sense of the problem, but lack
 // the constant of the objective, which the cutoffs have; the bound only
 // means something after the first relaxation, the incumbent after the
 // first integer solution
 const bool min = ( objsense != -1 );
 double solv = min ? Inf< double >() : - Inf< double >();
 double bndv = - solv;

 if( intinf[ MSK_IINF_MIO_NUM_INT_SOLUTIONS ] > 0 ) {
  solv = douinf[ MSK_DINF_MIO_OBJ_INT ];
  if( is_inf( solv ) )
   solv = min ? Inf< double >() : - Inf< double >();
  else
   solv += constant_value;
  }

 if( intinf[ MSK_IINF_MIO_NUM_RELAX ] > 0 ) {
  bndv = douinf[ MSK_DINF_MIO_OBJ_BOUND ];
  if( is_inf( bndv ) )
   bndv = min ? - Inf< double >() : Inf< double >();
  else
   bndv += constant_value;
  }

 f_cb_bound = bndv;
 f_cb_incumbent = solv;

 if( min ) {  // solv is an upper bound and bndv a lower bound
  if( ( bndv >= up_cut_off() ) || ( solv <= lw_cut_off() ) ) {
   f_cutoff_stop = true;
   return( 1 );
   }
  }
 else         // solv is a lower bound and bndv an upper bound
  if( ( solv >= up_cut_off() ) || ( bndv <= lw_cut_off() ) ) {
   f_cutoff_stop = true;
   return( 1 );
   }

 return( 0 );

 }  // end( MOSEKMILPSolver::callback )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

MSKsolstae MOSEKMILPSolver::solution_status( void ) const
{
 MSKbooleant def = 0;
 MSKsolstae sta = MSK_SOL_STA_UNKNOWN;
 if( ( MSK_solutiondef( task , f_soltype , & def ) == MSK_RES_OK ) && def )
  MSK_getsolsta( task , f_soltype , & sta );
 return( sta );
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::has_primal( void ) const
{
 switch( solution_status() ) {
  case( MSK_SOL_STA_OPTIMAL ):
  case( MSK_SOL_STA_INTEGER_OPTIMAL ):
  case( MSK_SOL_STA_PRIM_FEAS ):
  case( MSK_SOL_STA_PRIM_AND_DUAL_FEAS ): return( true );
  case( MSK_SOL_STA_UNKNOWN ): return( f_near_primal );
  default: return( false );
  }
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::near_primal( void ) const
{
 if( ( int_vars > 0 ) || ( f_soltype != MSK_SOL_ITR ) )
  return( false );

 MSKbooleant def = 0;
 if( ( MSK_solutiondef( task , MSK_SOL_ITR , & def ) != MSK_RES_OK ) ||
     ( ! def ) )
  return( false );

 double pobj , pcon , pvar , pbar , pcone , pacc , pdjc , pitg;
 double dobj , dcon , dvar , dbar , dcone , dacc;
 if( MSK_getsolutioninfonew( task , MSK_SOL_ITR , & pobj , & pcon , & pvar ,
			     & pbar , & pcone , & pacc , & pdjc , & pitg ,
			     & dobj , & dcon , & dvar , & dbar , & dcone ,
			     & dacc ) != MSK_RES_OK )
  return( false );
 const double viol = std::max( { pcon , pvar , pbar , pcone , pacc } );
 if( ! std::isfinite( viol ) )
  return( false );

 // the tolerances of the class of the problem MOSEK solves
 MSKint64t nacc = 0;
 MSKint32t nq = 0;
 MSK_getnumacc( task , & nacc );
 MSK_getnumqobjnz( task , & nq );
 MSKdparame tol = MSK_DPAR_INTPNT_TOL_PFEAS;
 MSKdparame rel = MSK_DPAR_INTPNT_TOL_NEAR_REL;
 if( ( nacc > 0 ) || ( numquadrows > 0 ) ) {
  tol = MSK_DPAR_INTPNT_CO_TOL_PFEAS;
  rel = MSK_DPAR_INTPNT_CO_TOL_NEAR_REL;
  }
 else
  if( nq > 0 ) {
   tol = MSK_DPAR_INTPNT_QO_TOL_PFEAS;
   rel = MSK_DPAR_INTPNT_QO_TOL_NEAR_REL;
   }
 double eps = 0 , rho = 0;
 if( MSK_getdouparam( task , tol , & eps ) != MSK_RES_OK )
  return( false );
 if( MSK_getdouparam( task , rel , & rho ) != MSK_RES_OK )
  rho = 0;

 // the largest finite bound of the rows and of the columns, and the constants
 // of the affine expressions of the cones
 double norm = 0;
 const auto bounds = [ & norm ]( const std::vector< MSKboundkeye > & bk ,
				 const std::vector< double > & bl ,
				 const std::vector< double > & bu ) {
  for( std::size_t i = 0 ; i < bk.size() ; ++i ) {
   if( ( bk[ i ] == MSK_BK_LO ) || ( bk[ i ] == MSK_BK_RA ) ||
       ( bk[ i ] == MSK_BK_FX ) )
    norm = std::max( norm , std::abs( bl[ i ] ) );
   if( ( bk[ i ] == MSK_BK_UP ) || ( bk[ i ] == MSK_BK_RA ) ||
       ( bk[ i ] == MSK_BK_FX ) )
    norm = std::max( norm , std::abs( bu[ i ] ) );
   }
  };

 MSKint32t m = 0 , n = 0;
 MSKint64t nafe = 0;
 MSK_getnumcon( task , & m );
 MSK_getnumvar( task , & n );
 MSK_getnumafe( task , & nafe );
 std::vector< MSKboundkeye > bk( std::max( m , n ) );
 std::vector< double > bl( bk.size() ) , bu( bk.size() );
 bk.resize( m );
 bl.resize( m );
 bu.resize( m );
 if( ( m > 0 ) && ( MSK_getconboundslice( task , 0 , m , bk.data() ,
					   bl.data() , bu.data() ) !=
		    MSK_RES_OK ) )
  return( false );
 bounds( bk , bl , bu );
 bk.resize( n );
 bl.resize( n );
 bu.resize( n );
 if( ( n > 0 ) && ( MSK_getvarboundslice( task , 0 , n , bk.data() ,
					   bl.data() , bu.data() ) !=
		    MSK_RES_OK ) )
  return( false );
 bounds( bk , bl , bu );
 if( nafe > 0 ) {
  std::vector< double > g( nafe );
  if( MSK_getafegslice( task , 0 , nafe , g.data() ) != MSK_RES_OK )
   return( false );
  for( const double v : g )
   norm = std::max( norm , std::abs( v ) );
  }

 return( viol <= eps * std::max( rho , 1.0 ) * ( 1 + norm ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue MOSEKMILPSolver::primal_value( void ) const
{
 double v = 0;
 MSK_getprimalobj( task , f_soltype , & v );
 return( v + constant_value );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue MOSEKMILPSolver::stopped_dual_bound( OFValue none ) const
{
 if( int_vars == 0 )
  return( none );

 MSKint32t nrelax = 0;
 MSK_getintinf( task , MSK_IINF_MIO_NUM_RELAX , & nrelax );
 if( nrelax <= 0 )
  return( none );

 double bound = 0;
 if( ( MSK_getdouinf( task , MSK_DINF_MIO_OBJ_BOUND , & bound ) !=
       MSK_RES_OK ) || is_inf( bound ) )
  return( none );
 return( bound + constant_value );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue MOSEKMILPSolver::get_lb( void )
{
 if( objsense != -1 ) {  // minimization problem- - - - - - - - - - - - - -
  switch( sol_status ) {
   case( kUnbounded ):  return( - Inf< OFValue >() );
   case( kInfeasible ): return( Inf< OFValue >() );
   case( kOK ):
    // the bound of the search for a MIP, which the gaps leave below the
    // incumbent, the optimal value otherwise
    if( int_vars > 0 )
     return( stopped_dual_bound( primal_value() ) );
    return( primal_value() );
   // a stopped solve, or one ended without accuracy, has no lower bound
   // but the one of the search of a MIP
   case( kLowPrecision ):
   case( kStopIter ):
   case( kCutOff ):
   case( kStopTime ):   return( stopped_dual_bound( - Inf< OFValue >() ) );
   case( kUnEval ):     return( f_cb_bound );
   default:             return( - Inf< OFValue >() );
   }
  }

 // maximization problem- - - - - - - - - - - - - - - - - - - - - - - - - - -
 switch( sol_status ) {
  case( kUnbounded ):  return( Inf< OFValue >() );
  case( kInfeasible ): return( - Inf< OFValue >() );
  case( kOK ):
  case( kLowPrecision ):
  case( kStopIter ):
  case( kCutOff ):
  case( kStopTime ):
   return( has_primal() ? primal_value() : - Inf< OFValue >() );
  case( kUnEval ):     return( f_cb_incumbent );
  default:             return( - Inf< OFValue >() );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue MOSEKMILPSolver::get_ub( void )
{
 if( objsense != -1 ) {  // minimization problem- - - - - - - - - - - - - -
  switch( sol_status ) {
   case( kUnbounded ):  return( - Inf< OFValue >() );
   case( kInfeasible ): return( Inf< OFValue >() );
   case( kOK ):
   case( kLowPrecision ):
   case( kStopIter ):
   case( kCutOff ):
   case( kStopTime ):
    return( has_primal() ? primal_value() : Inf< OFValue >() );
   case( kUnEval ):     return( f_cb_incumbent );
   default:             return( Inf< OFValue >() );
   }
  }

 // maximization problem- - - - - - - - - - - - - - - - - - - - - - - - - - -
 switch( sol_status ) {
  case( kUnbounded ):  return( Inf< OFValue >() );
  case( kInfeasible ): return( - Inf< OFValue >() );
  case( kOK ):
   if( int_vars > 0 )
    return( stopped_dual_bound( primal_value() ) );
   return( primal_value() );
  case( kLowPrecision ):
  case( kStopIter ):
  case( kCutOff ):
  case( kStopTime ):   return( stopped_dual_bound( Inf< OFValue >() ) );
  case( kUnEval ):     return( f_cb_bound );
  default:             return( Inf< OFValue >() );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue MOSEKMILPSolver::get_var_value( void )
{
 return( objsense == -1 ? get_lb() : get_ub() );
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( has_primal() );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 std::vector< double > x( numcols , 0 );
 if( numcols > 0 )
  check( MSK_getxxslice( task , f_soltype , 0 , numcols , x.data() ) ,
	 "get_var_solution" );

 MILPSolver::write_var_solution( x , solc );
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::has_var_direction( void )
{
 return( ( int_vars == 0 ) &&
	 ( solution_status() == MSK_SOL_STA_DUAL_INFEAS_CER ) );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::get_var_direction( Configuration * dirc )
{
 if( ! has_var_direction() )
  throw( std::logic_error( "MOSEKMILPSolver::get_var_direction: "
			   "no unbounded direction available" ) );

 // the primal certificate of dual infeasibility is in the primal part of
 // the solution
 std::vector< double > x( numcols , 0 );
 if( numcols > 0 )
  check( MSK_getxxslice( task , f_soltype , 0 , numcols , x.data() ) ,
	 "get_var_direction" );

 MILPSolver::write_var_solution( x , dirc );
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 if( int_vars > 0 )
  return( false );

 switch( solution_status() ) {
  case( MSK_SOL_STA_OPTIMAL ):
  case( MSK_SOL_STA_DUAL_FEAS ):
  case( MSK_SOL_STA_PRIM_AND_DUAL_FEAS ): return( true );
  default: return( false );
  }
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::is_dual_feasible( void )
{
 // MOSEK says whether the dual part of its solution is feasible
 return( has_dual_solution() );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( int_vars > 0 )
  throw( std::logic_error( "MOSEKMILPSolver::get_dual_solution: "
			   "no dual solution for a MIP" ) );

 std::vector< double > pi( numrows , 0 );
 if( numrows > 0 )
  check( MSK_gety( task , f_soltype , pi.data() ) , "get_dual_solution" );

 // y is slc - suc, and the reduced cost slx - sux: A' y + slx - sux = c
 // (+ Q x) for both senses of the objective
 std::vector< double > rc( numcols , 0 );
 if( numcols > 0 )
  check( MSK_getreducedcosts( task , f_soltype , 0 , numcols , rc.data() ) ,
	 "get_dual_solution" );

 MILPSolver::write_dual_solution( pi , rc , solc );
 get_cone_duals( nullptr );
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::has_dual_direction( void )
{
 return( ( int_vars == 0 ) &&
	 ( solution_status() == MSK_SOL_STA_PRIM_INFEAS_CER ) );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::get_dual_direction( Configuration * dirc )
{
 if( ! has_dual_direction() )
  throw( std::logic_error( "MOSEKMILPSolver::get_dual_direction: "
			   "no dual unbounded direction available" ) );

 // the certificate of primal infeasibility is in the dual part of the
 // solution: y = slc - suc, with y_i >= 0 on a row whose lower side is used
 // and y_i <= 0 on one whose upper side is, which is the sign of the Farkas
 // certificates of the other :MILPSolver. MOSEK gives it in the sign of the
 // dual of the problem as it is posed, so in a maximization y, slc, suc,
 // slx, sux and the doty of the cones have the opposite sign: they are
 // taken times s, so that the certificate is given as for a minimization,
 // whatever the sense, as write_dual_solution() wants it
 const double s = ( objsense == -1 ) ? -1 : 1;
 auto flip = [ s ]( std::vector< double > & v ) {
  if( s < 0 )
   for( auto & vi : v )
    vi = - vi;
  };

 std::vector< double > y( numrows , 0 );
 std::vector< double > slc( numrows , 0 ) , suc( numrows , 0 );
 if( numrows > 0 ) {
  check( MSK_gety( task , f_soltype , y.data() ) , "get_dual_direction" );
  check( MSK_getslc( task , f_soltype , slc.data() ) , "get_dual_direction" );
  check( MSK_getsuc( task , f_soltype , suc.data() ) , "get_dual_direction" );
  flip( y );
  flip( slc );
  flip( suc );
  }

 std::vector< double > slx( numcols , 0 ) , sux( numcols , 0 );
 if( numcols > 0 ) {
  check( MSK_getslxslice( task , f_soltype , 0 , numcols , slx.data() ) ,
	 "get_dual_direction" );
  check( MSK_getsuxslice( task , f_soltype , 0 , numcols , sux.data() ) ,
	 "get_dual_direction" );
  flip( slx );
  flip( sux );
  }

 // the value of the certificate, over the finite sides
 double value = 0;
 if( numrows > 0 ) {
  std::vector< MSKboundkeye > bk( numrows );
  std::vector< double > bl( numrows ) , bu( numrows );
  check( MSK_getconboundslice( task , 0 , numrows , bk.data() , bl.data() ,
			       bu.data() ) , "get_dual_direction" );
  for( int i = 0 ; i < numrows ; ++i ) {
   if( ( bk[ i ] == MSK_BK_LO ) || ( bk[ i ] == MSK_BK_RA ) ||
       ( bk[ i ] == MSK_BK_FX ) )
    value += bl[ i ] * slc[ i ];
   if( ( bk[ i ] == MSK_BK_UP ) || ( bk[ i ] == MSK_BK_RA ) ||
       ( bk[ i ] == MSK_BK_FX ) )
    value -= bu[ i ] * suc[ i ];
   }
  }

 // the multipliers of the columns, - A' y, those of the ray of the
 // homogeneous system, computed out of the matrix rather than taken as
 // slx - sux, so that they are those of y exactly
 std::vector< double > dj( numcols , 0 );
 if( numcols > 0 ) {
  std::vector< MSKboundkeye > bk( numcols );
  std::vector< double > bl( numcols ) , bu( numcols );
  check( MSK_getvarboundslice( task , 0 , numcols , bk.data() , bl.data() ,
			       bu.data() ) , "get_dual_direction" );
  for( int j = 0 ; j < numcols ; ++j ) {
   if( ( bk[ j ] == MSK_BK_LO ) || ( bk[ j ] == MSK_BK_RA ) ||
       ( bk[ j ] == MSK_BK_FX ) )
    value += bl[ j ] * slx[ j ];
   if( ( bk[ j ] == MSK_BK_UP ) || ( bk[ j ] == MSK_BK_RA ) ||
       ( bk[ j ] == MSK_BK_FX ) )
    value -= bu[ j ] * sux[ j ];
   }

  MSKint64t nnz = 0;
  check( MSK_getacolslicenumnz64( task , 0 , numcols , & nnz ) ,
	 "get_dual_direction" );
  if( nnz > 0 ) {
   std::vector< MSKint64t > ptrb( numcols ) , ptre( numcols );
   std::vector< MSKint32t > sub( nnz );
   std::vector< double > val( nnz );
   check( MSK_getacolslice64( task , 0 , numcols , nnz , ptrb.data() ,
			      ptre.data() , sub.data() , val.data() ) ,
	  "get_dual_direction" );
   for( int j = 0 ; j < numcols ; ++j )
    for( auto k = ptrb[ j ] ; k < ptre[ j ] ; ++k )
     dj[ j ] -= val[ k ] * y[ sub[ k ] ];
   }
  }

 // the ConeConstraint: - F' doty in the multipliers of the columns, and
 // - g' doty in the value, doty taken times s as y is; the duals that
 // get_cone_duals() writes in the ConeConstraint are those of MOSEK, which
 // in a maximization are already in the convention of a maximization, as
 // write_dual_solution() writes those of the rows
 std::vector< double > djc( numcols , 0 );
 value -= s * get_cone_duals( & djc );
 for( int j = 0 ; j < numcols ; ++j )
  dj[ j ] += s * djc[ j ];

 // the cone of tau [see f_tau] is left out: tau being free and its cone
 // holding at any x, a certificate has 0 on its column and on its support,
 // and what it has on the constant 1 / 2 only makes the value weaker, the
 // certificate of the Block being that of the rows, the bounds and the
 // ConeConstraint alone

 f_dual_direction_value = value;

 MILPSolver::write_dual_solution( y , dj , dirc , true );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::write_lp( const std::string & filename )
{
 pass_hessian();

 // the format is chosen from the extension of the file, so a name that has
 // none is written as an LP
 std::string name = filename;
 if( name.find_last_of( '.' ) == std::string::npos )
  name += has_cones() ? ".ptf" : ".lp";

 // names the LP format does not take (say, with brackets) are replaced by
 // the generic ones MOSEK makes up
 const auto write = [ & name ]( MSKtask_t t ) {
  auto res = MSK_writedata( t , name.c_str() );
  if( ( res >= MSK_RES_ERR_WRITE_LP_INVALID_VAR_NAMES ) &&
      ( res <= MSK_RES_ERR_WRITE_LP_DUPLICATE_CON_NAMES ) ) {
   MSKint32t generic = 0;
   MSK_getintparam( t , MSK_IPAR_WRITE_GENERIC_NAMES , & generic );
   MSK_putintparam( t , MSK_IPAR_WRITE_GENERIC_NAMES , MSK_ON );
   res = MSK_writedata( t , name.c_str() );
   MSK_putintparam( t , MSK_IPAR_WRITE_GENERIC_NAMES , generic );
   }
  return( res );
  };

 auto r = write( task );

 // a format that has neither free nor ranged rows, as the LP one, gets a
 // copy of the task with no free row, which binds nothing, and with each
 // ranged row lhs <= a'x <= rhs written as the two a'x >= lhs and
 // a'x <= rhs, the latter after all the rows: the model is the same
 if( ( r == MSK_RES_ERR_INVALID_FILE_FORMAT_FOR_FREE_CONSTRAINTS ) ||
     ( r == MSK_RES_ERR_INVALID_FILE_FORMAT_FOR_RANGED_CONSTRAINTS ) ) {
  MSKtask_t copy = nullptr;
  check( MSK_clonetask( task , & copy ) , "write_lp" );

  MSKint32t m = 0 , n = 0;
  MSK_getnumcon( copy , & m );
  MSK_getnumvar( copy , & n );
  std::vector< MSKint32t > free_rows , sub( n );
  std::vector< double > val( n );
  r = MSK_RES_OK;
  for( MSKint32t i = 0 ; ( i < m ) && ( r == MSK_RES_OK ) ; ++i ) {
   MSKboundkeye bk;
   double bl , bu;
   MSK_getconbound( copy , i , & bk , & bl , & bu );
   if( bk == MSK_BK_FR )
    free_rows.push_back( i );
   if( bk != MSK_BK_RA )
    continue;
   MSKint32t nz = 0;
   r = MSK_getarow( copy , i , & nz , sub.data() , val.data() );
   if( r == MSK_RES_OK )
    r = MSK_putconbound( copy , i , MSK_BK_LO , bl , bu );
   if( r == MSK_RES_OK )
    r = MSK_appendcons( copy , 1 );
   MSKint32t last = 0;
   MSK_getnumcon( copy , & last );
   if( r == MSK_RES_OK )
    r = MSK_putarow( copy , last - 1 , nz , sub.data() , val.data() );
   if( r == MSK_RES_OK )
    r = MSK_putconbound( copy , last - 1 , MSK_BK_UP , bl , bu );
   }

  if( ( r == MSK_RES_OK ) && ( ! free_rows.empty() ) )
   r = MSK_removecons( copy , free_rows.size() , free_rows.data() );
  if( r == MSK_RES_OK )
   r = write( copy );
  MSK_deletetask( & copy );
  }

 check( r , "write_lp" );
 }

/*--------------------------------------------------------------------------*/

int MOSEKMILPSolver::get_nodes( void ) const
{
 MSKint32t nodes = 0;
 MSK_getintinf( task , MSK_IINF_MIO_NUM_SOLVED_NODES , & nodes );
 return( nodes );
 }

/*--------------------------------------------------------------------------*/

int MOSEKMILPSolver::get_explored_nodes( void ) const
{
 return( get_nodes() );
 }

/*--------------------------------------------------------------------------*/

long MOSEKMILPSolver::get_left_nodes( void ) const
{
 MSKint32t nodes = 0;
 MSK_getintinf( task , MSK_IINF_MIO_NUM_ACTIVE_NODES , & nodes );
 return( nodes );
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::has_feasible_sol( void )
{
 return( has_primal() );
 }

/*--------------------------------------------------------------------------*/

double MOSEKMILPSolver::get_runtime( void ) const
{
 double t = 0;
 MSK_getdouinf( task , MSK_DINF_OPTIMIZER_TIME , & t );
 return( t );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_mip_starts(
                              std::vector< std::vector< int > > varidxs ,
                              std::vector< std::vector< double > > varvalues )
{
 if( varidxs.empty() || ( numcols == 0 ) )
  return;

 if( varidxs.size() > 1 )
  std::cout << "WARNING: MOSEK supports only one starting solution. "
	       "Only the first one will be used." << std::endl;

 // the values not given are the ones of the last integer solution, if any
 std::vector< double > x( numcols , 0 );
 MSKbooleant def = 0;
 if( ( MSK_solutiondef( task , MSK_SOL_ITG , & def ) == MSK_RES_OK ) && def )
  MSK_getxxslice( task , MSK_SOL_ITG , 0 , numcols , x.data() );

 const auto & idx = varidxs[ 0 ];
 const auto & val = varvalues[ 0 ];
 for( std::size_t k = 0 ; k < idx.size() && k < val.size() ; ++k )
  if( ( idx[ k ] >= 0 ) && ( idx[ k ] < numcols ) &&
      ( idx[ k ] != f_tau ) )
   x[ idx[ k ] ] = val[ k ];

 // tau at the least value its cone allows at the start [see f_tau], with
 // the q_j of now, which pass_tau() gives MOSEK only at the solve
 if( f_tau >= 0 ) {
  const double s = ( objsense == -1 ) ? -1 : 1;
  double t = 0;
  for( const int j : f_tau_supp )
   if( ( j >= 0 ) && ( j < int( q_hessian.size() ) ) )
    for( const auto & e : q_hessian[ j ] )
     if( e.first == j )
      t += std::max( 0.0 , s * e.second / 2 ) * x[ j ] * x[ j ];
  x[ f_tau ] = t;
  }

 check( MSK_putxxslice( task , MSK_SOL_ITG , 0 , numcols , x.data() ) ,
	"add_mip_starts" );
 check( MSK_putintparam( task , MSK_IPAR_MIO_CONSTRUCT_SOL , MSK_ON ) ,
	"add_mip_starts" );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR MODIFYING THE PROBLEM ---------------------*/
/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::var_modification( const VariableMod * mod )
{
 // call the method of MILPSolver to update dictionaries (and int_vars)
 MILPSolver::var_modification( mod );

 auto var = static_cast< const ColVariable * >( mod->variable() );
 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the Variable is not (yet) there (?)
  return;                   // nothing to do

 // react to changes in the integrality - - - - - - - - - - - - - - - - - - -
 if( ColVariable::is_integer( mod->old_state() ) !=
     ColVariable::is_integer( mod->new_state() ) )
  check( MSK_putvartype( task , idx , var_type( var ) ) ,
	 "var_modification" );

 // react to fix / unfix- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( Variable::is_fixed( mod->old_state() ) !=
     Variable::is_fixed( mod->new_state() ) ) {
  if( Variable::is_fixed( mod->new_state() ) )  // fix the variable
   put_var_bound( idx , { double( var->get_value() ) ,
			  double( var->get_value() ) } );
  else                                          // un fix the variable
   put_var_bound( idx , get_problem_bounds( *var ) );
  }
 }  // end( MOSEKMILPSolver::var_modification )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::objective_modification( const ObjectiveMod * mod )
{
 // call the method of MILPSolver to update sense direction
 MILPSolver::objective_modification( mod );

 // the cost of tau and the entries of its cone have the sign of the sense
 if( f_tau >= 0 ) {
  check( MSK_putcj( task , f_tau , objsense == -1 ? -1 : 1 ) ,
	 "objective_modification" );
  f_hessian_full = true;
  f_hessian_changed = true;
  }

 switch( mod->type() ) {
  case( ObjectiveMod::eSetMin ):
   check( MSK_putobjsense( task , MSK_OBJECTIVE_SENSE_MINIMIZE ) ,
	  "objective_modification" );
   break;
  case( ObjectiveMod::eSetMax ):
   check( MSK_putobjsense( task , MSK_OBJECTIVE_SENSE_MAXIMIZE ) ,
	  "objective_modification" );
   break;
  default:
   throw( std::invalid_argument( "MOSEKMILPSolver::objective_modification: "
				 "invalid type of ObjectiveMod" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::const_modification( const ConstraintMod * mod )
{
 auto * con = memo_cast< FRowConstraint * >( mod->constraint() );
 if( ! con )  // this should not happen
  return;     // but in case, nothing to do

 int index = index_of_constraint( con );
 if( index == Inf< int >() )  // the FRowConstraint is not (yet?) there
  return;                     // nothing to do

 std::array< double , 2 > sd;

 switch( mod->type() ) {
  case( ConstraintMod::eRelaxConst ):
   // a relaxed row is a free one, which MOSEK has
   sd = { - Inf< double >() , Inf< double >() };
   break;

  case( ConstraintMod::eEnforceConst ):
  case( RowConstraintMod::eChgLHS ):
  case( RowConstraintMod::eChgRHS ):
  case( RowConstraintMod::eChgBTS ):
   sd = row_sides( con );
   break;

  default:
   throw( std::invalid_argument( "MOSEKMILPSolver::const_modification: "
				 "invalid type of ConstraintMod" ) );
  }

 check( MSK_putconbound( task , index , bound_key( sd[ 0 ] , sd[ 1 ] ) ,
			 msk_side( sd[ 0 ] ) , msk_side( sd[ 1 ] ) ) ,
	"const_modification" );

 }  // end( MOSEKMILPSolver::const_modification )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::bound_modification( const OneVarConstraintMod * mod )
{
 auto con = static_cast< OneVarConstraint * >( mod->constraint() );
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 // a fixed Variable has its bounds used to fix it, hence a change of the
 // bounds is ignored here, as in the other :MILPSolver
 if( var->is_fixed() )
  return;

 auto vi = index_of_variable( var );
 if( vi == Inf< int >() )  // the ColVariable has been removed
  return;                  // is strange, but there is nothing to do

 switch( mod->type() ) {
  case( RowConstraintMod::eChgLHS ):
  case( RowConstraintMod::eChgRHS ):
  case( RowConstraintMod::eChgBTS ):
   put_var_bound( vi , get_problem_bounds( *var ) );
   break;
  default:
   throw( std::invalid_argument( "MOSEKMILPSolver::bound_modification: "
				 "invalid type of OneVarConstraintMod" ) );
  }
 }  // end( MOSEKMILPSolver::bound_modification )

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::add_columns( const std::vector< Variable * > & vars ,
                                   const GroupModification * gmod )
{
 // the entries are read before anything is written, so that a group that
 // turns out not to be a plain column can still be handed back to the
 // one-by-one path [see MILPSolver::read_column_group()]
 std::vector< const FRowConstraint * > econs;
 std::vector< Index > evars;
 std::vector< double > evals;
 std::vector< double > cost;

 if( ! read_column_group( vars , gmod , econs , evars , evals , cost ) )
  return( false );

 // the columns themselves, each born empty with its bounds and its type,
 // exactly as it is when the Modification arrive one by one, appended at
 // the end in the order of vars
 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 const int first = numcols;
 add_dynamic_variables( cvars );
 std::vector< int > vidx( vars.size() );
 std::iota( vidx.begin() , vidx.end() , first );

 // the entries, all in one call
 std::vector< MSKint32t > subi , subj;
 std::vector< double > valij;
 for( Index e = 0 ; e < econs.size() ; ++e ) {
  auto row = index_of_constraint( econs[ e ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there, which is
   continue;                  // what the handler does with it one by one
  subi.push_back( row );
  subj.push_back( vidx[ evars[ e ] ] );
  valij.push_back( evals[ e ] );
  }

 if( ! subi.empty() )
  check( MSK_putaijlist( task , subi.size() , subi.data() , subj.data() ,
			 valij.data() ) , "add_columns" );

 std::vector< MSKint32t > oidx;
 std::vector< double > oval;
 for( Index i = 0 ; i < vars.size() ; ++i )
  if( cost[ i ] != 0 ) {  // the column is born with a zero cost
   oidx.push_back( vidx[ i ] );
   oval.push_back( cost[ i ] );
   }

 if( ! oidx.empty() )
  check( MSK_putclist( task , oidx.size() , oidx.data() , oval.data() ) ,
	 "add_columns" );

 return( true );

 }  // end( MOSEKMILPSolver::add_columns )

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::remove_columns( const std::vector< Variable * > & vars ,
                                      const GroupModification * gmod )
{
 // deleting the column takes its coefficients away with it, so not one of
 // the rows it appears in is touched
 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 remove_dynamic_variables( cvars );

 return( true );

 }  // end( MOSEKMILPSolver::remove_columns )

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::change_coefficients(
                          const std::vector< const FunctionMod * > & mods )
{
 // nothing is written until the whole group has been read, so that a group
 // that turns out not to be a plain change of coefficients can still be
 // handed back to the one-by-one path
 std::vector< MSKint32t > rows , cols;
 std::vector< double > vals;

 // the costs, where a change is a delta on what the column has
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
   auto row = index_of_constraint( con );
   if( row == Inf< int >() )  // the Constraint is not (yet?) there, which is
    continue;                 // what the handler does with it one by one

   auto & cp = lf->get_v_var();
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i )
    if( auto idx = idxs[ i ] ; idx < Inf< Index >() ) {
     auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
     rows.push_back( row );
     cols.push_back( index_of_variable( var ) );
     vals.push_back( cp[ idx ].second *
                     constraints_weight( cp[ idx ].first , con ) );
     }

   continue;
   }

  if( memo_cast< const Objective * >( obs ) ) {
   // the deltas describe queued changes, not the live Function state
   const double w = objective_weight( lf );  // as one by one
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
    if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
     ocols.push_back( idx );
     odeltas.push_back( w * modl->delta()[ i ] );
     }
    }

   continue;
   }

  return( false );  // a Function of something this Solver does not have
  }

 // an entry named twice takes the last value, as one at a time
 if( ! rows.empty() )
  check( MSK_putaijlist( task , rows.size() , rows.data() , cols.data() ,
			 vals.data() ) , "change_coefficients" );

 if( ! ocols.empty() )
  change_obj_costs( ocols , odeltas , true );

 return( true );

 }  // end( MOSEKMILPSolver::change_coefficients )

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::change_variables(
                          const std::vector< const VariableMod * > & mods )
{
 // a change of integrality is one call per column anyway, and it has to be
 // executed in the order it comes with the fixings: the batch is refused
 for( auto mod : mods )
  if( ColVariable::is_integer( mod->old_state() ) !=
      ColVariable::is_integer( mod->new_state() ) )
   return( false );

 // a column named twice keeps the last state, exactly as it does when the
 // Modification arrive one by one
 std::map< int , std::array< double , 2 > > bnds;

 for( auto mod : mods ) {
  // the bookkeeping of the base class is the same it does one by one
  MILPSolver::var_modification( mod );

  if( Variable::is_fixed( mod->old_state() ) ==
      Variable::is_fixed( mod->new_state() ) )
   continue;  // nothing that reaches the model

  auto var = static_cast< const ColVariable * >( mod->variable() );
  auto vi = index_of_variable( var );
  if( vi == Inf< int >() )  // the Variable is not (yet) there
   continue;

  if( Variable::is_fixed( mod->new_state() ) )  // fix it at its value
   bnds[ vi ] = { double( var->get_value() ) , double( var->get_value() ) };
  else                                          // give its bounds back
   bnds[ vi ] = get_problem_bounds( *var );
  }

 std::vector< int > idx;
 std::vector< std::array< double , 2 > > bd;
 for( const auto & el : bnds ) {
  idx.push_back( el.first );
  bd.push_back( el.second );
  }
 put_var_bounds( idx , bd );

 return( true );

 }  // end( MOSEKMILPSolver::change_variables )

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::change_bounds(
                   const std::vector< const OneVarConstraintMod * > & mods )
{
 // the last word on a column the group touches more than once is the one
 // that goes out
 std::map< int , std::array< double , 2 > > bnds;

 for( auto mod : mods ) {
  switch( mod->type() ) {
   case( RowConstraintMod::eChgLHS ):
   case( RowConstraintMod::eChgRHS ):
   case( RowConstraintMod::eChgBTS ):
    break;
   default:  // nothing has been written yet, so the group can still be
    return( false );  // taken apart and each of them throw on its own
   }

  auto con = static_cast< OneVarConstraint * >( mod->constraint() );
  auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
  if( ! var )  // this should never happen
   continue;   // but in case, there is nothing to do

  // a fixed Variable has its bounds used to fix it [see
  // bound_modification()]
  if( var->is_fixed() )
   continue;

  auto vi = index_of_variable( var );
  if( vi == Inf< int >() )  // the ColVariable has been removed
   continue;

  bnds[ vi ] = get_problem_bounds( *var );
  }

 std::vector< int > idx;
 std::vector< std::array< double , 2 > > bd;
 for( const auto & el : bnds ) {
  idx.push_back( el.first );
  bd.push_back( el.second );
  }
 put_var_bounds( idx , bd );

 return( true );

 }  // end( MOSEKMILPSolver::change_bounds )

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::change_sides(
                      const std::vector< const RowConstraintMod * > & mods )
{
 std::map< int , std::array< double , 2 > > sides;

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

  auto index = index_of_constraint( con );
  if( index == Inf< int >() )  // the FRowConstraint is not (yet?) there,
   continue;                   // which is what the handler does one by one

  sides[ index ] = row_sides( con );
  }

 std::vector< int > idx;
 std::vector< std::array< double , 2 > > sd;
 for( const auto & el : sides ) {
  idx.push_back( el.first );
  sd.push_back( el.second );
  }
 put_con_bounds( idx , sd );

 return( true );

 }  // end( MOSEKMILPSolver::change_sides )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::objective_function_modification(
						     const FunctionMod * mod )
{
 auto f = mod->function();
 const double w = objective_weight( f );

 // C05FunctionModLin - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto modl = memo_cast< const C05FunctionModLin * >( mod ) ) {

  if( memo_cast< const LinearFunction * >( f ) ) {
   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
               "MOSEKMILPSolver: unknown type of C05FunctionModLin" ) );

   // the delta() of the Modification is applied to the cost, which is
   // (potentially) a sum of terms; queued deltas are applied even if a
   // later Modification has removed the Variable from the live Function
   std::vector< int > cidx;
   std::vector< double > delta;
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
    if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
     cidx.push_back( idx );
     delta.push_back( w * modl->delta()[ i ] );
     }
    }

   change_obj_costs( cidx , delta , true );
   return;
   }

  if( memo_cast< const DQuadFunction * >( f ) ) {
   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
               "MOSEKMILPSolver: unknown type of C05FunctionModLin" ) );

   // as for a LinearFunction, queued deltas are applied even if a later
   // Modification has removed the Variable from the live Function, whose
   // removal then takes away its coefficient as it was [see
   // removal_deltas()]; a Variable that is not a column has nothing to
   // change
   std::vector< int > cidx;
   std::vector< double > delta;
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i )
    if( auto c = index_of_variable(
                  static_cast< const ColVariable * >( modl->vars()[ i ] ) ) ;
        c < Inf< int >() ) {
     cidx.push_back( c );
     delta.push_back( w * modl->delta()[ i ] );
     }

   change_obj_costs( cidx , delta , true );
   return;
   }

  throw( std::invalid_argument(
             "MOSEKMILPSolver: unknown type of Objective Function" ) );
  }

 // C05FunctionMod- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto modl = memo_cast< const C05FunctionMod * >( mod ) ) {

  if( modl->type() == C05FunctionMod::NothingChanged ) {
   const auto shift = modl->shift();

   if( ( shift == FunctionMod::INFshift ) ||
       ( shift == - FunctionMod::INFshift ) || std::isnan( shift ) )
    throw( std::logic_error(
               "MOSEKMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Objective Function" ) );

   constant_value += w * shift;
   return;
   }

  auto qf = memo_cast< const QuadFunction * >( f );
  auto dqf = memo_cast< const DQuadFunction * >( f );
  if( ( ! qf ) && ( ! dqf ) )
   throw( std::logic_error(
              "MOSEKMILPSolver::objective_function_modification: "
              "unexpected *C05FunctionMod* from Linear Objective" ) );

  if( auto modld = memo_cast< const DQuadFunctionModRngd * >( modl ) ;
      modld || memo_cast< const DQuadFunctionModSbst * >( modl ) ) {
   // the delta() gives the difference between the new and the old value of
   // both the linear and the quadratic coefficient
   c_Vec_p_Var * vars;
   c_v_coeff_pair * delta_coeff;
   if( modld ) {
    vars = & modld->vars();
    delta_coeff = & modld->delta();
    }
   else {
    auto modls = static_cast< const DQuadFunctionModSbst * >( modl );
    vars = & modls->vars();
    delta_coeff = & modls->delta();
    }

   std::vector< int > cidx;
   std::vector< double > delta;
   auto dcoeffit = delta_coeff->begin();

   for( auto v : *vars ) {
    const auto c = index_of_variable(
                             static_cast< const ColVariable * >( v ) );
    if( c < Inf< int >() ) {  // [see the linear case above]
     cidx.push_back( c );
     delta.push_back( w * std::get< 0 >( *dcoeffit ) );
     add_to_diagonal( c , 2 * w * std::get< 1 >( *dcoeffit ) );
     }
    ++dcoeffit;
    }

   change_obj_costs( cidx , delta , true );
   return;
   }

  if( auto modlq = memo_cast< const QuadFunctionModSbst * >( modl ) ) {
   // one coefficient at a time for each Modification
   c_Vec_p_Var vars = modlq->vars();
   if( vars.size() != 2 )
    throw( std::logic_error(
               "MOSEKMILPSolver::objective_function_modification: "
               "expected single coefficient Modification in "
               "QuadFunctionModSbst" ) );

   int idx1 = index_of_variable( static_cast< ColVariable * >( vars[ 0 ] ) );
   int idx2 = index_of_variable( static_cast< ColVariable * >( vars[ 1 ] ) );
   add_to_hessian( idx1 , idx2 , w * modlq->delta() );
   return;
   }

  throw( std::logic_error(
             "MOSEKMILPSolver: unknown type of *QuadFunctionMod*" ) );
  }

 }  // end( MOSEKMILPSolver::objective_function_modification )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::set_linear_objective(
					   const std::vector< double > & obj )
{
 if( obj.empty() )
  return;
 check( MSK_putcslice( task , 0 , MSKint32t( obj.size() ) , obj.data() ) ,
	"set_linear_objective" );

 // obj has 0 on tau, whose cost is s [see f_tau]
 if( ( f_tau >= 0 ) && ( f_tau < int( obj.size() ) ) )
  check( MSK_putcj( task , f_tau , objsense == -1 ? -1 : 1 ) ,
	 "set_linear_objective" );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::set_quadratic_objective(
				      const std::vector< int > & cols ,
				      const std::vector< double > & vals )
{
 // a problem born linear has no Hessian: it is loaded again if it gets a
 // quadratic term
 if( q_hessian.size() < std::size_t( numcols ) ) {
  if( std::any_of( vals.begin() , vals.end() ,
                   []( double v ) { return( v != 0 ); } ) )
   f_reset = true;
  return;
  }

 // the Hessian holds 2 q on its diagonal: what changes is added to it
 for( std::size_t i = 0 ; i < cols.size() ; ++i ) {
  const int j = cols[ i ];
  double old = 0;
  const auto & col = q_hessian[ j ];
  auto it = std::lower_bound( col.begin() , col.end() , j ,
                              []( const auto & e , int r ) {
                               return( e.first < r ); } );
  if( ( it != col.end() ) && ( it->first == j ) )
   old = it->second;
  add_to_hessian( j , j , 2 * vals[ i ] - old );
  }
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::set_matrix_coefficients(
		       const std::vector< const FRowConstraint * > & rows ,
		       const std::vector< int > & cols ,
		       const std::vector< double > & vals )
{
 std::vector< MSKint32t > r , c;
 std::vector< double > v;
 for( std::size_t i = 0 ; i < rows.size() ; ++i ) {
  const auto row = index_of_constraint( rows[ i ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there
   continue;
  r.push_back( row );
  c.push_back( cols[ i ] );
  v.push_back( vals[ i ] );
  }
 if( ! r.empty() )
  check( MSK_putaijlist( task , MSKint32t( r.size() ) , r.data() , c.data() ,
			 v.data() ) , "set_matrix_coefficients" );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::constraint_function_modification(
						     const FunctionMod * mod )
{
 auto lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )
  return;

 auto row = index_of_constraint( con );
 if( row == Inf< int >() )  // the constraint is not (yet?) there
  return;

 auto modl = memo_cast< const C05FunctionModLin * >( mod );
 if( ! modl )
  throw( std::logic_error(
             "MOSEKMILPSolver::constraint_function_modification: "
             "unexpected *C05FunctionModLin* from FRowConstraint" ) );

 Subset idxs;
 if( auto modlr = memo_cast< const C05FunctionModLinRngd * >( modl ) )
  idxs = lf->map_index( modl->vars() , modlr->range() );
 else
  if( auto modls = memo_cast< const C05FunctionModLinSbst * >( modl ) )
   idxs = lf->map_index( modl->vars() , modls->subset() );
  else
   throw( std::logic_error(
              "MOSEKMILPSolver::constraint_function_modification: "
              "unknown type of C05FunctionModLin" ) );

 auto idxit = idxs.begin();
 auto & cp = lf->get_v_var();
 std::vector< MSKint32t > rows , cols;
 std::vector< double > vals;

 for( auto v : modl->vars() )
  if( auto idx = *( idxit++ ) ; idx < Inf< Index >() ) {
   rows.push_back( row );
   cols.push_back( index_of_variable(
                               static_cast< const ColVariable * >( v ) ) );
   vals.push_back( cp[ idx ].second *
                   constraints_weight( cp[ idx ].first , con ) );
   }

 if( ! rows.empty() )
  check( MSK_putaijlist( task , rows.size() , rows.data() , cols.data() ,
			 vals.data() ) , "constraint_function_modification" );

 }  // end( MOSEKMILPSolver::constraint_function_modification )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::objective_fvars_modification(
						 const FunctionModVars * mod )
{
 // this is called in response to Variable being added to / removed from the
 // Objective; all Variable are supposed to exist at the time this is called,
 // so index_of_variable() is always correct

 if( mod->vars().empty() )
  return;

 if( ( ! memo_cast< const LinearFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const DQuadFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const QuadFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "MOSEKMILPSolver: this type of FunctionModVars is not handled"
				) );

 std::vector< int > indices;
 std::vector< double > values;

 auto f = mod->function();
 const double w = objective_weight( f );

 if( memo_cast< const LinearFunction * >( f ) ) {
  // the coefficients of an addition and the deltas of a removal refer to
  // the issuing Function only, and they are applied to the total cost in
  // arrival order
  const Function::Vec_FunctionValue * delta = nullptr;
  if( mod->added() ) {
   auto modl = memo_cast< const LinearFunctionModVarsAddd * >( mod );
   if( ! modl )
    throw( std::invalid_argument(
               "MOSEKMILPSolver: invalid LinearFunction addition" ) );
   delta = & modl->coeff();
   }
  else
   if( auto modr = memo_cast< const C05FunctionModVarsRngd * >( mod ) ) {
    if( modr->has_linear_delta() )
     delta = & modr->linear_delta();
    }
   else
    if( auto mods = memo_cast< const C05FunctionModVarsSbst * >( mod ) )
     if( mods->has_linear_delta() )
      delta = & mods->linear_delta();

  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
   auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
   if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
    indices.push_back( idx );
    // removals without a delta keep zeroing the cost
    values.push_back( delta ? w * ( *delta )[ i ] : 0.0 );
    }
   }

  change_obj_costs( indices , values , delta != nullptr , ! mod->added() );
  return;
  }

 if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
  if( ! mod->added() ) {  // the Variable leave the Objective, and so does
   // every term they appear in, but for the coefficients that the other
   // Objective give them
   for( auto v : mod->vars() )
    if( auto idx = index_of_variable( static_cast< const ColVariable * >( v ) )
        ; idx < Inf< int >() )
     indices.push_back( idx );

   zero_hessian_vars( indices );
   remove_from_objective( mod );
   return;
   }

  auto modq = memo_cast< const QuadFunctionModVarsAddd * >( mod );
  if( ! modq )
   throw( std::invalid_argument(
              "MOSEKMILPSolver: unexpected type of Objective Function "
              "Modification" ) );

  // the off-diagonal terms; the diagonal ones and the linear coefficients
  // follow below, a QuadFunction being a DQuadFunction
  for( auto t : modq->od_terms() ) {
   auto var1 = qf->get_active_var( std::get< 0 >( t ) );
   auto var2 = qf->get_active_var( std::get< 1 >( t ) );
   int idx1 = index_of_variable( static_cast< const ColVariable * >( var1 ) );
   int idx2 = index_of_variable( static_cast< const ColVariable * >( var2 ) );
   if( ( idx1 < Inf< int >() ) && ( idx2 < Inf< int >() ) )
    add_to_hessian( idx1 , idx2 , ( w * std::get< 2 >( t ) ) );
   }
  }

 if( memo_cast< const DQuadFunction * >( f ) ) {
  if( ! mod->added() ) {  // the Variable leave the Objective of f
   remove_from_objective( mod );
   return;
   }

  auto modq = memo_cast< const DQuadFunctionModVarsAddd * >( mod );
  if( ! modq )
   throw( std::invalid_argument(
              "MOSEKMILPSolver: unexpected type of Objective Function "
              "Modification" ) );

  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
   auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
   if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
    indices.push_back( idx );
    values.push_back( w * modq->coeff()[ i ].first );
    add_to_diagonal( idx , 2 * w * modq->coeff()[ i ].second );
    }
   }

  change_obj_costs( indices , values , true );
  return;
  }

 throw( std::invalid_argument(
            "MOSEKMILPSolver::objective_fvars_modification: "
            "unknown type of Objective Function" ) );

 }  // end( MOSEKMILPSolver::objective_fvars_modification )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_from_objective( const FunctionModVars * mod )
{
 // the coefficients that the other Objective give the Variable stay: those
 // of the Function of mod are taken away [see removal_deltas()], or, when
 // mod does not carry them, the coefficients are set to those of the
 // objective as it is [see objective_coefficients()]
 std::vector< int > didx , aidx;
 std::vector< double > dval , aval;
 for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
  auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
  const auto idx = index_of_variable( var );
  if( idx >= Inf< int >() )
   continue;
  const auto d = removal_deltas( mod , i );
  if( std::isnan( d[ 0 ] ) || std::isnan( d[ 1 ] ) ) {
   const auto c = objective_coefficients( * var );
   set_hessian( idx , idx , 2 * c[ 1 ] );
   aidx.push_back( idx );
   aval.push_back( c[ 0 ] );
   }
  else {
   add_to_diagonal( idx , 2 * d[ 1 ] );
   didx.push_back( idx );
   dval.push_back( d[ 0 ] );
   }
  }
 change_obj_costs( didx , dval , true , true );
 change_obj_costs( aidx , aval , false );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::constraint_fvars_modification(
						const FunctionModVars * mod )
{
 auto lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 if( mod->vars().empty() )
  return;

 if( ( ! memo_cast< const C05FunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "MOSEKMILPSolver: this type of FunctionModVars is not handled"
				) );

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )  // non-FRowConstraint Mods are silently ignored
  return;

 auto cidx = index_of_constraint( con );
 if( cidx == Inf< int >() )
  return;

 auto nav = lf->get_num_active_var();

 // the Modification are managed asynchronously with the model changes: the
 // added Variable may no longer be active in the LinearFunction, in which
 // case their coefficient is 0, as that of the removed ones
 std::vector< MSKint32t > rows , cols;
 std::vector< double > vals;
 for( auto v : mod->vars() ) {
  auto var = static_cast< const ColVariable * >( v );
  if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() ) {
   double value = 0;
   if( mod->added() ) {
    auto idx = lf->is_active( var );
    value = idx < nav ?
            lf->get_coefficient( idx ) * constraints_weight( var , con ) : 0;
    }
   rows.push_back( cidx );
   cols.push_back( vidx );
   vals.push_back( value );
   }
  }

 if( ! rows.empty() )
  check( MSK_putaijlist( task , rows.size() , rows.data() , cols.data() ,
			 vals.data() ) , "constraint_fvars_modification" );

 }  // end( MOSEKMILPSolver::constraint_fvars_modification )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_dynamic_constraint( const FRowConstraint * con )
{
 add_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // the rows are appended at the end of the task, in the order of cons,
 // which is the one the dictionaries give them
 std::vector< MSKint64t > ptrb , ptre;
 std::vector< MSKint32t > index;
 std::vector< double > value;
 std::vector< std::array< double , 2 > > sd;

 const auto idx_of = [ this ]( const ColVariable * v ) {
                      return( index_of_variable( v ) );
                      };

 // a quadratic row has its linear part in the matrix and its quadratic
 // one in q, by its position in rows, as at the load
 std::vector< const FRowConstraint * > rows;
 std::vector< std::pair< int , std::map< mat_indices , double > > > q;
 std::vector< int > lind;
 std::vector< double > lval;
 for( auto * c : cons ) {
  if( ! c )
   continue;

  auto lf = memo_cast< const LinearFunction * >( c->get_function() );
  if( ( ! lf ) && ( ! is_quad_function( c->get_function() ) ) )
   throw( std::invalid_argument(
             "MOSEKMILPSolver::add_dynamic_constraints: the FRowConstraint "
             "is neither linear nor quadratic" ) );
  // refused as at the load, which the next compute() does again
  if( ( ! lf ) && ( ! v_cone.empty() ) )
   refuse( "MOSEKMILPSolver::add_dynamic_constraints: quadratic rows "
	   "together with ConeConstraint are not supported by MOSEK, use the "
	   "cone form of the Block" );

  ptrb.push_back( index.size() );
  if( lf )
   scatter_lf_to_csr( lf , idx_of , index , value );
  else {
   q.emplace_back( int( rows.size() ) , std::map< mat_indices , double >() );
   read_quad_row( *c , lind , lval , q.back().second );
   index.insert( index.end() , lind.begin() , lind.end() );
   value.insert( value.end() , lval.begin() , lval.end() );
   }
  rows.push_back( c );
  ptre.push_back( index.size() );
  sd.push_back( row_sides( c ) );
  }

 if( rows.empty() )
  return;

 // the dictionaries of all the rows at once
 register_dynamic_constraints( rows );

 MSKint32t first = 0;
 MSK_getnumcon( task , & first );
 const MSKint32t n = rows.size();

 check( MSK_appendcons( task , n ) , "add_dynamic_constraints" );
 if( ! index.empty() )
  check( MSK_putarowslice64( task , first , first + n , ptrb.data() ,
			     ptre.data() , index.data() , value.data() ) ,
	 "add_dynamic_constraints" );

 std::vector< int > idx( n );
 std::iota( idx.begin() , idx.end() , first );
 put_con_bounds( idx , sd );

 // the quadratic parts, as at the load [see load_problem()]
 for( const auto & [ k , qk ] : q ) {
  if( qk.empty() )
   continue;
  std::vector< MSKint32t > qi , qj;
  std::vector< double > qv;
  for( const auto & [ ij , v ] : qk ) {
   qi.push_back( std::max( ij.first , ij.second ) );
   qj.push_back( std::min( ij.first , ij.second ) );
   qv.push_back( ( ij.first == ij.second ) ? 2 * v : v );
   }
  check( MSK_putqconk( task , first + k , qv.size() , qi.data() ,
		       qj.data() , qv.data() ) , "add_dynamic_constraints" );
  }

 }  // end( MOSEKMILPSolver::add_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_dynamic_variable( const ColVariable * var )
{
 add_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 if( vars.empty() )
  return;

 // the columns are appended at the end of the task, in the order of vars,
 // which is the one the dictionaries give them
 const MSKint32t first = numcols;
 register_dynamic_variables( vars );

 const MSKint32t k = vars.size();
 std::vector< MSKboundkeye > bk( k );
 std::vector< double > bl( k ) , bu( k );
 std::vector< MSKint32t > isub;
 for( MSKint32t i = 0 ; i < k ; ++i ) {
  auto var = vars[ i ];
  auto bd = get_problem_bounds( *var );
  fix_bounds( *var , bd );  // a Variable may come already fixed
  bk[ i ] = bound_key( bd[ 0 ] , bd[ 1 ] );
  bl[ i ] = msk_side( bd[ 0 ] );
  bu[ i ] = msk_side( bd[ 1 ] );
  if( var_type( var ) == MSK_VAR_TYPE_INT )
   isub.push_back( first + i );
  }

 // the columns are born continuous, with no entry and a zero cost
 check( MSK_appendvars( task , k ) , "add_dynamic_variables" );
 check( MSK_putvarboundslice( task , first , first + k , bk.data() ,
			      bl.data() , bu.data() ) ,
	"add_dynamic_variables" );
 if( ! isub.empty() ) {
  std::vector< MSKvariabletypee > type( isub.size() , MSK_VAR_TYPE_INT );
  check( MSK_putvartypelist( task , isub.size() , isub.data() ,
			     type.data() ) , "add_dynamic_variables" );
  }

 // the columns are born with no quadratic term, out of the support of tau
 q_hessian.resize( numcols );
 f_tau_pos.resize( numcols , -1 );

 }  // end( MOSEKMILPSolver::add_dynamic_variables )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_dynamic_bound( const OneVarConstraint * con )
{
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )
  throw( std::logic_error( "MOSEKMILPSolver::add_dynamic_bound: "
			   "added a bound on no Variable" ) );

 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )
  throw( std::logic_error( "MOSEKMILPSolver::add_dynamic_bound: "
			   "added a bound on unknown Variable" ) );

 if( var->is_fixed() )  // the bounds of a fixed Variable are its value
  return;

 put_var_bound( idx , get_problem_bounds( *var ) );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_dynamic_constraint( const FRowConstraint * con )
{
 remove_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_dynamic_constraints(
                         const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // the rows to delete, with the indices of the task as it is now
 std::vector< MSKint32t > sub;
 sub.reserve( cons.size() );
 for( auto * con : cons ) {
  int index = index_of_dynamic_constraint( con );
  if( index == Inf< int >() )
   throw( std::runtime_error( "MOSEKMILPSolver::remove_dynamic_constraints: "
			      "dynamic constraint not found" ) );
  sub.push_back( index );
  }
 std::sort( sub.begin() , sub.end() );
 sub.erase( std::unique( sub.begin() , sub.end() ) , sub.end() );

 check( MSK_removecons( task , sub.size() , sub.data() ) ,
	"remove_dynamic_constraints" );

 // the dictionaries (only), all at once
 forget_dynamic_constraints( cons );

 }  // end( MOSEKMILPSolver::remove_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_dynamic_variable( const ColVariable * var )
{
 remove_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 if( vars.empty() )
  return;

 // the columns to delete, with the indices of the task as it is now
 std::vector< int > del;
 del.reserve( vars.size() );
 for( auto * var : vars ) {
  int index = index_of_dynamic_variable( var );
  if( index == Inf< int >() )
   throw( std::runtime_error( "MOSEKMILPSolver::remove_dynamic_variables: "
			      "dynamic variable not found" ) );
  del.push_back( index );
  }
 std::sort( del.begin() , del.end() );
 del.erase( std::unique( del.begin() , del.end() ) , del.end() );

 std::vector< MSKint32t > sub( del.begin() , del.end() );
 check( MSK_removevars( task , sub.size() , sub.data() ) ,
	"remove_dynamic_variables" );

 // MOSEK takes the columns away from its quadratic part and from F, the
 // copies follow
 remove_hessian_columns( del );
 remove_tau_columns( del );

 // the dictionaries (only), all at once
 forget_dynamic_variables( vars );

 }  // end( MOSEKMILPSolver::remove_dynamic_variables )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_dynamic_bound( const OneVarConstraint * con )
{
 // this only works because the removed OneVarConstraint is not cleared,
 // hence the ColVariable it was about can be found
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 int idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the ColVariable has been removed
  return;                   // is strange, but there is nothing to do

 if( var->is_fixed() )  // the bounds of a fixed Variable are its value
  return;

 put_var_bound( idx , get_problem_bounds( *var ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::dynamic_modification( const BlockModAD * mod )
{
 if( ( numquadrows > 0 ) && is_cone_mod( mod ) && mod->is_added() )
  throw( std::invalid_argument( "MOSEKMILPSolver::dynamic_modification: "
   "quadratic rows together with ConeConstraint are not supported by "
   "MOSEK, use the cone form of the Block" ) );

 // a quadratic Objective given to MOSEK as such is to be written as the
 // cone of tau [see f_tau], which loading the problem again does
 if( ( f_tau < 0 ) && ( q_hessian_nnz > 0 ) && is_cone_mod( mod ) &&
     mod->is_added() ) {
  f_reset = true;
  return;
  }
 MILPSolver::dynamic_modification( mod );
 }

/*--------------------------------------------------------------------------*/

MSKint64t MOSEKMILPSolver::cone_domain( const ConeConstraint & c )
{
 const MSKint64t k = c.get_dimension();
 if( c.is_relaxed() ) {
  auto it = m_free_domain.find( k );
  if( it != m_free_domain.end() )
   return( it->second );
  MSKint64t dom = 0;
  check( MSK_appendrdomain( task , k , & dom ) , "cone_domain" );
  m_free_domain.emplace( k , dom );
  return( dom );
  }

 const int kind = c.get_cone_kind();
 double par = 0;
 if( kind == ConeConstraint::ePowerCone )
  par = static_cast< const PowerConeConstraint & >( c ).get_alpha();
 const auto key = std::make_tuple( kind , k , par );
 auto it = m_domain.find( key );
 if( it != m_domain.end() )
  return( it->second );

 MSKint64t dom = 0;
 switch( kind ) {
  case( ConeConstraint::eSOCone ):
   check( MSK_appendquadraticconedomain( task , k , & dom ) , "cone_domain" );
   break;
  case( ConeConstraint::eRotatedSOCone ):
   check( MSK_appendrquadraticconedomain( task , k , & dom ) ,
	  "cone_domain" );
   break;
  case( ConeConstraint::eExpCone ):
   check( MSK_appendprimalexpconedomain( task , & dom ) , "cone_domain" );
   break;
  case( ConeConstraint::ePowerCone ): {
   const double alpha[ 2 ] = { par , 1 - par };
   check( MSK_appendprimalpowerconedomain( task , k , 2 , alpha , & dom ) ,
	  "cone_domain" );
   break;
   }
  default:
   throw( std::logic_error( "MOSEKMILPSolver::cone_domain: unknown cone" ) );
  }
 m_domain.emplace( key , dom );
 return( dom );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::release_all_cones( void )
{
 // every ACC of the task gets the free domain, and every row of F is
 // emptied, with its g zeroed
 MSKint64t nacc = 0;
 MSKint64t nafe = 0;
 MSK_getnumacc( task , & nacc );
 MSK_getnumafe( task , & nafe );

 v_free_acc.clear();
 v_free_afe.clear();
 v_slot_acc.clear();
 for( MSKint64t a = 0 ; a < nacc ; ++a ) {
  const auto & afe = v_acc_afe[ a ];
  auto it = m_free_domain.find( afe.size() );
  MSKint64t dom = 0;
  if( it != m_free_domain.end() )
   dom = it->second;
  else {
   check( MSK_appendrdomain( task , afe.size() , & dom ) ,
	  "release_all_cones" );
   m_free_domain.emplace( afe.size() , dom );
   }
  check( MSK_putacc( task , a , dom , afe.size() , afe.data() , nullptr ) ,
	 "release_all_cones" );
  }
 // the last ones first, so that they are taken in increasing order
 for( MSKint64t a = nacc ; a-- > 0 ; )
  v_free_acc.push_back( a );

 if( nafe > 0 ) {
  std::vector< MSKint64t > afe( nafe );
  std::iota( afe.begin() , afe.end() , 0 );
  check( MSK_emptyafefrowlist( task , nafe , afe.data() ) ,
	 "release_all_cones" );
  std::vector< double > zero( nafe , 0 );
  check( MSK_putafeglist( task , nafe , afe.data() , zero.data() ) ,
	 "release_all_cones" );
  for( MSKint64t r = nafe ; r-- > 0 ; )
   v_free_afe.push_back( r );
  }
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_cones( const std::vector< int > & slots )
{
 put_cones( slots , true );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::change_cones( const std::vector< int > & slots )
{
 put_cones( slots , false );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::put_cones( const std::vector< int > & slots ,
				 bool fresh )
{
 if( v_slot_acc.size() < v_cone.size() )
  v_slot_acc.resize( v_cone.size() , -1 );

 // the rows of F of each cone, its own ones if it has an ACC, as many as
 // its dimension, taken from the free ones and then appended
 std::vector< MSKint64t > afe;        // all the rows, cone after cone
 std::vector< MSKint32t > nnz;        // the nonzeros of each row
 std::vector< MSKint64t > ptr;        // the start of each row
 std::vector< MSKint32t > ind;        // the columns
 std::vector< double > val;           // the coefficients
 std::vector< double > g;             // the constants
 std::vector< MSKint64t > dom;        // the domain of each cone
 std::vector< MSKint64t > first;      // where its rows start in afe
 std::vector< int > beg , cind;
 std::vector< double > cval , cg;
 MSKint64t nafe = 0;
 MSK_getnumafe( task , & nafe );
 MSKint64t appended = 0;

 for( auto slot : slots ) {
  const auto c = v_cone[ slot ];
  const MSKint64t k = c->get_dimension();
  cone_map( slot , beg , cind , cval , cg );

  first.push_back( afe.size() );
  const MSKint64t acc = fresh ? -1 : v_slot_acc[ slot ];
  if( acc >= 0 ) {
   // a changed cone keeps its rows, as many as its dimension
   auto & mine = v_acc_afe[ acc ];
   while( MSKint64t( mine.size() ) > k ) {
    v_free_afe.push_back( mine.back() );
    mine.pop_back();
    }
   afe.insert( afe.end() , mine.begin() , mine.end() );
   }
  for( MSKint64t i = afe.size() - first.back() ; i < k ; ++i )
   if( ! v_free_afe.empty() ) {
    afe.push_back( v_free_afe.back() );
    v_free_afe.pop_back();
    }
   else
    afe.push_back( nafe + appended++ );

  for( MSKint64t i = 0 ; i < k ; ++i ) {
   ptr.push_back( ind.size() + beg[ i ] );
   nnz.push_back( beg[ i + 1 ] - beg[ i ] );
   }
  ind.insert( ind.end() , cind.begin() , cind.end() );
  val.insert( val.end() , cval.begin() , cval.end() );
  g.insert( g.end() , cg.begin() , cg.end() );
  dom.push_back( cone_domain( *c ) );
  }

 if( appended > 0 )
  check( MSK_appendafes( task , appended ) , "put_cones" );
 if( ! afe.empty() ) {
  check( MSK_putafefrowlist( task , afe.size() , afe.data() , nnz.data() ,
			     ptr.data() , ind.size() , ind.data() ,
			     val.data() ) , "put_cones" );
  check( MSK_putafeglist( task , afe.size() , afe.data() , g.data() ) ,
	 "put_cones" );
  }

 // the ACC: the cone's own, a free one, or a new one, these appended in one
 // call
 std::vector< MSKint64t > ndom , nafe_list;
 std::vector< int > nslot;
 for( std::size_t i = 0 ; i < slots.size() ; ++i ) {
  const int slot = slots[ i ];
  const MSKint64t k = v_cone[ slot ]->get_dimension();
  const MSKint64t * rows = afe.data() + first[ i ];
  MSKint64t acc = fresh ? -1 : v_slot_acc[ slot ];
  if( ( acc < 0 ) && ( ! v_free_acc.empty() ) ) {
   acc = v_free_acc.back();
   v_free_acc.pop_back();
   }
  if( acc >= 0 ) {
   check( MSK_putacc( task , acc , dom[ i ] , k , rows , nullptr ) ,
	  "put_cones" );
   v_acc_afe[ acc ].assign( rows , rows + k );
   v_slot_acc[ slot ] = acc;
   }
  else {
   ndom.push_back( dom[ i ] );
   nafe_list.insert( nafe_list.end() , rows , rows + k );
   nslot.push_back( slot );
   }
  }

 if( ! nslot.empty() ) {
  MSKint64t nacc = 0;
  MSK_getnumacc( task , & nacc );
  check( MSK_appendaccs( task , ndom.size() , ndom.data() ,
			 nafe_list.size() , nafe_list.data() , nullptr ) ,
	 "put_cones" );
  std::size_t pos = 0;
  for( auto slot : nslot ) {
   const auto k = v_cone[ slot ]->get_dimension();
   v_acc_afe.emplace_back( nafe_list.begin() + pos ,
			   nafe_list.begin() + pos + k );
   pos += k;
   v_slot_acc[ slot ] = nacc++;
   }
  }
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::take_afes( MSKint64t k ,
				 std::vector< MSKint64t > & rows )
{
 rows.clear();
 for( ; ( MSKint64t( rows.size() ) < k ) && ( ! v_free_afe.empty() ) ; ) {
  rows.push_back( v_free_afe.back() );
  v_free_afe.pop_back();
  }
 if( MSKint64t( rows.size() ) < k ) {
  MSKint64t nafe = 0;
  MSK_getnumafe( task , & nafe );
  const MSKint64t more = k - rows.size();
  check( MSK_appendafes( task , more ) , "take_afes" );
  for( MSKint64t r = 0 ; r < more ; ++r )
   rows.push_back( nafe + r );
  }
 }

/*--------------------------------------------------------------------------*/

MSKint64t MOSEKMILPSolver::take_acc( MSKint64t dom ,
				     const std::vector< MSKint64t > & rows )
{
 MSKint64t acc = 0;
 if( ! v_free_acc.empty() ) {
  acc = v_free_acc.back();
  v_free_acc.pop_back();
  check( MSK_putacc( task , acc , dom , rows.size() , rows.data() ,
		     nullptr ) , "take_acc" );
  v_acc_afe[ acc ] = rows;
  return( acc );
  }
 MSK_getnumacc( task , & acc );
 check( MSK_appendacc( task , dom , rows.size() , rows.data() , nullptr ) ,
	"take_acc" );
 v_acc_afe.push_back( rows );
 return( acc );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::load_tau( void )
{
 f_tau_acc = -1;
 f_tau_afe.clear();
 f_tau_neg = 0;
 f_tau_q.clear();
 f_tau_r = 1;
 if( f_tau < 0 )
  return;

 // the column, free, with cost s
 check( MSK_putvarbound( task , f_tau , MSK_BK_FR , - MSK_INFINITY ,
			 MSK_INFINITY ) , "load_tau" );
 check( MSK_putcj( task , f_tau , objsense == -1 ? -1 : 1 ) , "load_tau" );

 // the cone ( tau , 1/2 , ... ), the entries of the support being written
 // by pass_tau()
 const MSKint64t k = f_tau_supp.size() + 2;
 take_afes( k , f_tau_afe );
 const MSKint32t col = f_tau;
 const double one = 1;
 const double half = 0.5;
 check( MSK_putafefentrylist( task , 1 , f_tau_afe.data() , & col , & one ) ,
	"load_tau" );
 check( MSK_putafeglist( task , 1 , f_tau_afe.data() + 1 , & half ) ,
	"load_tau" );

 MSKint64t dom = 0;
 const auto key = std::make_tuple( int( ConeConstraint::eRotatedSOCone ) ,
				   k , 0.0 );
 if( auto it = m_domain.find( key ) ; it != m_domain.end() )
  dom = it->second;
 else {
  check( MSK_appendrquadraticconedomain( task , k , & dom ) , "load_tau" );
  m_domain.emplace( key , dom );
  }
 f_tau_acc = take_acc( dom , f_tau_afe );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::pass_tau( void )
{
 // q_j is half the diagonal of q_hessian, which has nothing else [see
 // mark_hessian()]; sqrt( s q_j ) is written only for s q_j >= 0, since a
 // nonconvex objective is not to be solved as another one, and those that
 // are below 0 beyond the rounding are counted [see guts_of_compute()]
 const double s = ( objsense == -1 ) ? -1 : 1;
 const std::size_t n = f_tau_supp.size();
 std::vector< double > q( n , 0 );
 double big = 0;
 for( std::size_t i = 0 ; i < n ; ++i ) {
  const int j = f_tau_supp[ i ];
  if( ( j >= 0 ) && ( j < int( q_hessian.size() ) ) )
   for( const auto & e : q_hessian[ j ] ) {
    if( e.first != j )
     throw( std::logic_error( "MOSEKMILPSolver::pass_tau: an off-diagonal "
			      "term with ConeConstraint" ) );
    q[ i ] = s * e.second / 2;
    }
  big = std::max( big , std::abs( q[ i ] ) );
  }

 // a free position has an empty row of F, which is left as it is
 f_tau_neg = 0;
 std::vector< MSKint64t > afe;
 std::vector< MSKint32t > col;
 std::vector< double > val;
 afe.reserve( n );
 col.reserve( n );
 val.reserve( n );
 for( std::size_t i = 0 ; i < n ; ++i ) {
  if( f_tau_supp[ i ] < 0 )
   continue;
  if( q[ i ] < - 1e-12 * big )
   ++f_tau_neg;
  afe.push_back( f_tau_afe[ i + 2 ] );
  col.push_back( f_tau_supp[ i ] );
  val.push_back( std::sqrt( std::max( 0.0 , q[ i ] ) ) );
  }
 f_tau_q = q;

 if( ! afe.empty() )
  check( MSK_putafefentrylist( task , afe.size() , afe.data() , col.data() ,
			       val.data() ) , "pass_tau" );
 }

/*--------------------------------------------------------------------------*/

bool MOSEKMILPSolver::add_to_tau( int j )
{
 if( ( f_tau < 0 ) || ( f_tau_acc < 0 ) || ( f_tau_afe.size() < 2 ) )
  return( false );

 if( f_tau_pos.size() <= std::size_t( j ) )
  f_tau_pos.resize( j + 1 , -1 );

 // a free position first: its row of F is empty
 if( ! f_tau_free.empty() ) {
  const int i = f_tau_free.back();
  f_tau_free.pop_back();
  f_tau_supp[ i ] = j;
  f_tau_pos[ j ] = i;
  if( std::size_t( i ) < f_tau_q.size() )
   f_tau_q[ i ] = 0;
  return( true );
  }

 // otherwise one more row of F, and the domain one larger
 std::vector< MSKint64t > row;
 take_afes( 1 , row );
 f_tau_afe.push_back( row.front() );
 f_tau_pos[ j ] = f_tau_supp.size();
 f_tau_supp.push_back( j );
 f_tau_q.push_back( 0 );

 const MSKint64t k = f_tau_afe.size();
 MSKint64t dom = 0;
 const auto key = std::make_tuple( int( ConeConstraint::eRotatedSOCone ) ,
				   k , 0.0 );
 if( auto it = m_domain.find( key ) ; it != m_domain.end() )
  dom = it->second;
 else {
  check( MSK_appendrquadraticconedomain( task , k , & dom ) ,
	 "add_to_tau" );
  m_domain.emplace( key , dom );
  }
 check( MSK_putacc( task , f_tau_acc , dom , k , f_tau_afe.data() ,
		    nullptr ) , "add_to_tau" );
 v_acc_afe[ f_tau_acc ] = f_tau_afe;
 return( true );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_tau_columns( const std::vector< int > & del )
{
 if( ( f_tau < 0 ) || del.empty() )
  return;

 // MOSEK has taken the entries of the removed columns out of F: their
 // rows stay in the cone, empty, and their positions become free
 for( std::size_t i = 0 ; i < f_tau_supp.size() ; ++i ) {
  if( f_tau_supp[ i ] < 0 )
   continue;
  f_tau_supp[ i ] = shifted_index( f_tau_supp[ i ] , del );
  if( f_tau_supp[ i ] < 0 ) {
   f_tau_free.push_back( i );
   if( i < f_tau_q.size() )
    f_tau_q[ i ] = 0;
   }
  }

 // the rows of the free positions are emptied, also if MOSEK has done it
 std::vector< MSKint64t > rows;
 for( std::size_t i = 0 ; i < f_tau_supp.size() ; ++i )
  if( f_tau_supp[ i ] < 0 )
   rows.push_back( f_tau_afe[ i + 2 ] );
 if( ! rows.empty() )
  check( MSK_emptyafefrowlist( task , rows.size() , rows.data() ) ,
	 "remove_tau_columns" );

 f_tau_pos.assign( numcols - del.size() , -1 );
 for( std::size_t i = 0 ; i < f_tau_supp.size() ; ++i )
  if( f_tau_supp[ i ] >= 0 )
   f_tau_pos[ f_tau_supp[ i ] ] = i;
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::scale_tau( void )
{
 if( ( f_tau < 0 ) || ( f_tau_afe.size() < 2 ) )
  return;

 // sum_j s q_j x_j^2 at the values of the ColVariable in the Block
 double est = 0;
 for( std::size_t i = 0 ; i < f_tau_supp.size() ; ++i )
  if( ( i < f_tau_q.size() ) && ( f_tau_supp[ i ] >= 0 ) )
   if( auto var = variable_with_index( f_tau_supp[ i ] ) ) {
    const double x = var->get_value();
    if( std::isfinite( x ) )
     est += std::max( 0.0 , f_tau_q[ i ] ) * x * x;
    }

 const double r = ( est > 0 ) ? std::sqrt( 2 * est ) : 1;
 if( ( r < 4 * f_tau_r ) && ( r > f_tau_r / 4 ) )
  return;

 // ( tau / r , r / 2 , ... ): 2 ( tau / r ) ( r / 2 ) = tau
 f_tau_r = r;
 const MSKint32t col = f_tau;
 const double inv = 1 / r;
 const double half = r / 2;
 check( MSK_putafefentrylist( task , 1 , f_tau_afe.data() , & col ,
			      & inv ) , "scale_tau" );
 check( MSK_putafeglist( task , 1 , f_tau_afe.data() + 1 , & half ) ,
	"scale_tau" );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::release_cone( int slot )
{
 const MSKint64t acc = v_slot_acc[ slot ];
 if( acc < 0 )
  return;
 auto & afe = v_acc_afe[ acc ];
 const MSKint64t k = afe.size();

 auto it = m_free_domain.find( k );
 MSKint64t dom = 0;
 if( it != m_free_domain.end() )
  dom = it->second;
 else {
  check( MSK_appendrdomain( task , k , & dom ) , "release_cone" );
  m_free_domain.emplace( k , dom );
  }
 check( MSK_putacc( task , acc , dom , k , afe.data() , nullptr ) ,
	"release_cone" );
 if( k > 0 ) {
  check( MSK_emptyafefrowlist( task , k , afe.data() ) , "release_cone" );
  std::vector< double > zero( k , 0 );
  check( MSK_putafeglist( task , k , afe.data() , zero.data() ) ,
	 "release_cone" );
  }

 v_free_afe.insert( v_free_afe.end() , afe.begin() , afe.end() );
 v_free_acc.push_back( acc );
 v_slot_acc[ slot ] = -1;
 }

/*--------------------------------------------------------------------------*/

double MOSEKMILPSolver::get_cone_duals( std::vector< double > * dj )
{
 double gd = 0;
 std::vector< double > doty;
 std::vector< int > beg , ind;
 std::vector< double > val , g;
 for( std::size_t slot = 0 ; slot < v_cone.size() ; ++slot ) {
  auto c = memo_cast< VectorConeConstraint * >( v_cone[ slot ] );
  if( ( ! c ) || ( slot >= v_slot_acc.size() ) || ( v_slot_acc[ slot ] < 0 ) )
   continue;
  if( c->is_relaxed() ) {
   c->set_dual( nullptr );
   continue;
   }
  const auto k = c->get_dimension();
  doty.resize( k );
  check( MSK_getaccdoty( task , f_soltype , v_slot_acc[ slot ] ,
			 doty.data() ) , "get_cone_duals" );
  if( dj ) {
   cone_map( slot , beg , ind , val , g );
   for( Index i = 0 ; i < k ; ++i ) {
    gd += g[ i ] * doty[ i ];
    for( int p = beg[ i ] ; p < beg[ i + 1 ] ; ++p )
     ( *dj )[ ind[ p ] ] -= val[ p ] * doty[ i ];
    }
   }
  for( auto & d : doty )
   d = - d;
  c->set_dual( doty );
  }
 return( gd );
 }

/*--------------------------------------------------------------------------*/

std::string MOSEKMILPSolver::msk_int_par_map( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ):   return( "MSK_IPAR_MIO_MAX_NUM_BRANCHES" );
  case( intMaxSol ):    return( "MSK_IPAR_MIO_MAX_NUM_SOLUTIONS" );
  case( intMaxThread ): return( "MSK_IPAR_NUM_THREADS" );
  }

 if( ( par >= intFirstMOSEKPar ) && ( par < intLastAlgParMOSEKS ) )
  return( SMSpp_to_MOSEK_int_pars[ par - intFirstMOSEKPar ] );

 return( "" );
 }

/*--------------------------------------------------------------------------*/

std::vector< std::string > MOSEKMILPSolver::msk_dbl_par_map( idx_type par )
 const
{
 using v_str = std::vector< std::string >;

 switch( par ) {
  case( dblMaxTime ): return( v_str{ "MSK_DPAR_OPTIMIZER_MAX_TIME" } );
  case( dblRelAcc ):  return( v_str{ "MSK_DPAR_MIO_TOL_REL_GAP" } );
  case( dblAbsAcc ):  return( v_str{ "MSK_DPAR_MIO_TOL_ABS_GAP" } );
  case( dblFAccSol ):
   return( v_str{ "MSK_DPAR_INTPNT_TOL_PFEAS" ,
		  "MSK_DPAR_INTPNT_QO_TOL_PFEAS" ,
		  "MSK_DPAR_INTPNT_CO_TOL_PFEAS" , "MSK_DPAR_BASIS_TOL_X" ,
		  "MSK_DPAR_MIO_TOL_FEAS" } );
  case( dblIntFeasTol ):
   return( v_str{ "MSK_DPAR_MIO_TOL_ABS_RELAX_INT" } );
  }

 if( ( par >= dblFirstMOSEKPar ) && ( par < dblLastAlgParMOSEKS ) )
  return( v_str{ SMSpp_to_MOSEK_dbl_pars[ par - dblFirstMOSEKPar ] } );

 return( v_str() );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::set_par( idx_type par , int value )
{
 if( par == intLogVerb ) {
  log_verbosity = value;
  check( MSK_putintparam( task , MSK_IPAR_LOG , std::max( value , 0 ) ) ,
	 "set_par" );
  link_log();
  return;
  }

 const auto name = msk_int_par_map( par );
 if( ! name.empty() ) {
  auto r = MSK_putnaintparam( task , name.c_str() , value );
  if( r != MSK_RES_OK )
   throw( std::invalid_argument( "MOSEKMILPSolver::set_par: " + name +
				 " = " + std::to_string( value ) +
				 " refused with " + code_text( r ) ) );
  return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

void MOSEKMILPSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblUpCutOff ): UpCutOff = value; return;
  case( dblLwCutOff ): LwCutOff = value; return;
  case( dblMaxTime ):
   // MOSEK has no time limit when it is negative
   if( value >= Inf< double >() )
    value = -1;
   else
    value = std::max( value , 0.0 );
   break;
  }

 const auto names = msk_dbl_par_map( par );
 if( ! names.empty() ) {
  for( const auto & name : names ) {
   auto r = MSK_putnadouparam( task , name.c_str() , value );
   if( r != MSK_RES_OK )
    throw( std::invalid_argument( "MOSEKMILPSolver::set_par: " + name +
				  " = " + std::to_string( value ) +
				  " refused with " + code_text( r ) ) );
   }
  return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

void MOSEKMILPSolver::set_par( idx_type par , std::string && value )
{
 if( par == strLogFileName ) {
  f_log_file = value;
  link_log();
  return;
  }

 if( ( par >= strFirstMOSEKSymPar ) && ( par < strLastAlgParMOSEKS ) ) {
  const auto & name = SMSpp_to_MOSEK_int_pars[ par - strFirstMOSEKSymPar ];
  auto r = MSK_putparam( task , name.c_str() , value.c_str() );
  if( r != MSK_RES_OK )
   throw( std::invalid_argument( "MOSEKMILPSolver::set_par: " + name +
				 " = " + value + " refused with " +
				 code_text( r ) ) );
  return;
  }

 if( ( par >= strFirstMOSEKPar ) && ( par < strFirstMOSEKSymPar ) ) {
  const auto & name = SMSpp_to_MOSEK_str_pars[ par - strFirstMOSEKPar ];
  auto r = MSK_putnastrparam( task , name.c_str() , value.c_str() );
  if( r != MSK_RES_OK )
   throw( std::invalid_argument( "MOSEKMILPSolver::set_par: " + name +
				 " = " + value + " refused with " +
				 code_text( r ) ) );
  return;
  }

 MILPRelaxationSolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MOSEKMILPSolver::get_num_int_par( void ) const {
 return( MILPRelaxationSolver::get_num_int_par()
	 + intLastAlgParMOSEKS - intLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

Solver::idx_type MOSEKMILPSolver::get_num_dbl_par( void ) const {
 return( MILPRelaxationSolver::get_num_dbl_par()
	 + dblLastAlgParMOSEKS - dblLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

Solver::idx_type MOSEKMILPSolver::get_num_str_par( void ) const {
 return( MILPRelaxationSolver::get_num_str_par()
	 + strLastAlgParMOSEKS - strLastAlgParMRS );
 }

/*--------------------------------------------------------------------------*/

// the defaults of MOSEK are those of a task that nobody has touched, which
// is made once and kept for the whole process

static MSKtask_t default_task( MSKenv_t env )
{
 static std::mutex m;
 static MSKtask_t dt = nullptr;
 std::lock_guard< std::mutex > lock( m );
 if( ! dt )
  if( MSK_maketask( env , 0 , 0 , & dt ) != MSK_RES_OK )
   dt = nullptr;
 return( dt );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

// the value of the MOSEK int parameter name in the task t, as its symbolic
// name if it has one, or else as the number; empty if it cannot be read

static std::string int_par_symbol( MSKenv_t env , MSKtask_t t ,
                                   const std::string & name )
{
 MSKint32t value = 0;
 if( ( ! t ) ||
     ( MSK_getnaintparam( t , name.c_str() , & value ) != MSK_RES_OK ) )
  return( "" );
 MSKparametertypee type;
 MSKint32t which = 0;
 std::array< char , MSK_MAX_STR_LEN > buf = {};
 if( ( MSK_whichparam( t , name.c_str() , & type , & which ) ==
       MSK_RES_OK ) && ( type == MSK_PAR_INT_TYPE ) &&
     ( MSK_iparvaltosymnam( env , MSKiparame( which ) , value ,
                            buf.data() ) == MSK_RES_OK ) && buf[ 0 ] )
  return( buf.data() );
 return( std::to_string( value ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

int MOSEKMILPSolver::get_dflt_int_par( idx_type par ) const
{
 if( par == intLogVerb )
  return( 0 );

 const auto name = msk_int_par_map( par );
 if( ! name.empty() )
  if( auto dt = default_task( env ) ) {
   MSKint32t value = 0;
   if( MSK_getnaintparam( dt , name.c_str() , & value ) == MSK_RES_OK )
    return( value );
   }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

double MOSEKMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( Inf< double >() );
  case( dblLwCutOff ): return( - Inf< double >() );
  case( dblMaxTime ):  return( Inf< double >() );
  }

 const auto names = msk_dbl_par_map( par );
 if( ! names.empty() )
  if( auto dt = default_task( env ) ) {
   double value = 0;
   if( MSK_getnadouparam( dt , names[ 0 ].c_str() , & value ) == MSK_RES_OK )
    return( value );
   }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & MOSEKMILPSolver::get_dflt_str_par( idx_type par ) const
{
 static thread_local std::string value;

 if( ( par >= strFirstMOSEKSymPar ) && ( par < strLastAlgParMOSEKS ) ) {
  value = int_par_symbol( env , default_task( env ) , SMSpp_to_MOSEK_int_pars[
                                            par - strFirstMOSEKSymPar ] );
  return( value );
  }

 if( ( par >= strFirstMOSEKPar ) && ( par < strFirstMOSEKSymPar ) ) {
  value.clear();
  if( auto dt = default_task( env ) ) {
   std::array< char , MSK_MAX_STR_LEN > buf = {};
   MSKint32t len = 0;
   if( MSK_getnastrparam( dt , SMSpp_to_MOSEK_str_pars[
                            par - strFirstMOSEKPar ].c_str() ,
                          buf.size() , & len , buf.data() ) == MSK_RES_OK )
    value = buf.data();
   }
  return( value );
  }

 return( MILPRelaxationSolver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int MOSEKMILPSolver::get_int_par( idx_type par ) const
{
 if( par == intLogVerb )
  return( log_verbosity );

 const auto name = msk_int_par_map( par );
 if( ! name.empty() ) {
  MSKint32t value = 0;
  if( MSK_getnaintparam( task , name.c_str() , & value ) == MSK_RES_OK )
   return( value );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

double MOSEKMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( UpCutOff );
  case( dblLwCutOff ): return( LwCutOff );
  }

 const auto names = msk_dbl_par_map( par );
 if( ! names.empty() ) {
  double value = 0;
  if( MSK_getnadouparam( task , names[ 0 ].c_str() , & value ) ==
      MSK_RES_OK ) {
   if( ( par == dblMaxTime ) && ( value < 0 ) )
    return( Inf< double >() );
   return( value );
   }
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & MOSEKMILPSolver::get_str_par( idx_type par ) const
{
 static thread_local std::string value;

 if( par == strLogFileName )
  return( f_log_file );

 if( ( par >= strFirstMOSEKSymPar ) && ( par < strLastAlgParMOSEKS ) ) {
  value = int_par_symbol( env , task , SMSpp_to_MOSEK_int_pars[
                                            par - strFirstMOSEKSymPar ] );
  return( value );
  }

 if( ( par >= strFirstMOSEKPar ) && ( par < strFirstMOSEKSymPar ) ) {
  std::array< char , MSK_MAX_STR_LEN > buf = {};
  MSKint32t len = 0;
  value.clear();
  if( MSK_getnastrparam( task , SMSpp_to_MOSEK_str_pars[
                           par - strFirstMOSEKPar ].c_str() ,
                         buf.size() , & len , buf.data() ) == MSK_RES_OK )
   value = buf.data();
  return( value );
  }

 return( MILPRelaxationSolver::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MOSEKMILPSolver::int_par_str2idx(
					     const std::string & name ) const
{
 idx_type idx = MILPRelaxationSolver::int_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 auto it = std::find( SMSpp_to_MOSEK_int_pars.begin() ,
		      SMSpp_to_MOSEK_int_pars.end() , name );
 if( it != SMSpp_to_MOSEK_int_pars.end() )
  return( MOSEK_to_SMSpp_int_pars[ std::distance(
                             SMSpp_to_MOSEK_int_pars.begin() , it ) ].second );

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & MOSEKMILPSolver::int_par_idx2str( idx_type idx ) const
{
 if( ( idx >= intFirstMOSEKPar ) && ( idx < intLastAlgParMOSEKS ) )
  return( SMSpp_to_MOSEK_int_pars[ idx - intFirstMOSEKPar ] );

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MOSEKMILPSolver::dbl_par_str2idx(
					     const std::string & name ) const
{
 idx_type idx = MILPRelaxationSolver::dbl_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 auto it = std::find( SMSpp_to_MOSEK_dbl_pars.begin() ,
		      SMSpp_to_MOSEK_dbl_pars.end() , name );
 if( it != SMSpp_to_MOSEK_dbl_pars.end() )
  return( MOSEK_to_SMSpp_dbl_pars[ std::distance(
                             SMSpp_to_MOSEK_dbl_pars.begin() , it ) ].second );

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & MOSEKMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 if( ( idx >= dblFirstMOSEKPar ) && ( idx < dblLastAlgParMOSEKS ) )
  return( SMSpp_to_MOSEK_dbl_pars[ idx - dblFirstMOSEKPar ] );

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MOSEKMILPSolver::str_par_str2idx(
					     const std::string & name ) const
{
 idx_type idx = MILPRelaxationSolver::str_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 auto it = std::find( SMSpp_to_MOSEK_str_pars.begin() ,
		      SMSpp_to_MOSEK_str_pars.end() , name );
 if( it != SMSpp_to_MOSEK_str_pars.end() )
  return( MOSEK_to_SMSpp_str_pars[ std::distance(
                             SMSpp_to_MOSEK_str_pars.begin() , it ) ].second );

 // an int parameter of MOSEK by its name, given its symbolic value
 auto iit = std::find( SMSpp_to_MOSEK_int_pars.begin() ,
		       SMSpp_to_MOSEK_int_pars.end() , name );
 if( iit != SMSpp_to_MOSEK_int_pars.end() )
  return( strFirstMOSEKSymPar + idx_type( std::distance(
                                   SMSpp_to_MOSEK_int_pars.begin() , iit ) ) );

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & MOSEKMILPSolver::str_par_idx2str( idx_type idx ) const
{
 if( ( idx >= strFirstMOSEKSymPar ) && ( idx < strLastAlgParMOSEKS ) )
  return( SMSpp_to_MOSEK_int_pars[ idx - strFirstMOSEKSymPar ] );

 if( ( idx >= strFirstMOSEKPar ) && ( idx < strFirstMOSEKSymPar ) )
  return( SMSpp_to_MOSEK_str_pars[ idx - strFirstMOSEKPar ] );

 return( MILPRelaxationSolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

#ifdef MILPSolver_DEBUG

void MOSEKMILPSolver::check_status( void )
{
 MSKint32t n = 0;
 MSK_getnumvar( task , & n );
 if( numcols != n )
  DEBUG_LOG( "numcols is " << numcols << " but MSK_getnumvar returns "
	     << n << std::endl );

 MSK_getnumcon( task , & n );
 if( numrows != n )
  DEBUG_LOG( "numrows is " << numrows << " but MSK_getnumcon returns "
	     << n << std::endl );

 // a free position of the cone of tau has an empty row of F
 for( std::size_t i = 0 ; i < f_tau_supp.size() ; ++i )
  if( ( f_tau_supp[ i ] < 0 ) && ( i + 2 < f_tau_afe.size() ) ) {
   MSKint32t nz = 0;
   MSK_getafefrownumnz( task , f_tau_afe[ i + 2 ] , & nz );
   if( nz )
    DEBUG_LOG( "the free position " << i << " of tau has " << nz
	       << " entries in F" << std::endl );
   }

 MILPSolver::check_status();
 }

#endif

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE METHODS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::check( MSKrescodee r , const char * where ) const
{
 // the warnings, below 1000, are no error
 if( ( r == MSK_RES_OK ) || ( r < 1000 ) )
  return;

 throw( std::runtime_error( std::string( "MOSEKMILPSolver::" ) + where +
			    ": MOSEK failed with " + code_text( r ) ) );
 }

/*--------------------------------------------------------------------------*/

MSKboundkeye MOSEKMILPSolver::bound_key( double lo , double up )
{
 const bool fl = ( lo > - Inf< double >() ) && ( ! is_inf( lo ) );
 const bool fu = ( up < Inf< double >() ) && ( ! is_inf( up ) );

 if( fl && fu )
  return( lo == up ? MSK_BK_FX : MSK_BK_RA );
 if( fl )
  return( MSK_BK_LO );
 if( fu )
  return( MSK_BK_UP );
 return( MSK_BK_FR );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MOSEKMILPSolver::row_sides(
					     const FRowConstraint * con )
{
 return( std::array< double , 2 >{ double( con->get_lhs() ) ,
				   double( con->get_rhs() ) } );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::put_var_bound( int j ,
				     const std::array< double , 2 > & bd )
{
 check( MSK_putvarbound( task , j , bound_key( bd[ 0 ] , bd[ 1 ] ) ,
			 msk_side( bd[ 0 ] ) , msk_side( bd[ 1 ] ) ) ,
	"put_var_bound" );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::put_var_bounds(
			 const std::vector< int > & idx ,
			 const std::vector< std::array< double , 2 > > & bd )
{
 if( idx.empty() )
  return;

 std::vector< MSKint32t > sub( idx.begin() , idx.end() );
 std::vector< MSKboundkeye > bk( idx.size() );
 std::vector< double > bl( idx.size() ) , bu( idx.size() );
 for( std::size_t k = 0 ; k < idx.size() ; ++k ) {
  bl[ k ] = bd[ k ][ 0 ];
  bu[ k ] = bd[ k ][ 1 ];
  bk[ k ] = bound_key( bl[ k ] , bu[ k ] );
  bl[ k ] = msk_side( bl[ k ] );
  bu[ k ] = msk_side( bu[ k ] );
  }

 check( MSK_putvarboundlist( task , sub.size() , sub.data() , bk.data() ,
			     bl.data() , bu.data() ) , "put_var_bounds" );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::put_con_bounds(
			 const std::vector< int > & idx ,
			 const std::vector< std::array< double , 2 > > & sd )
{
 if( idx.empty() )
  return;

 std::vector< MSKint32t > sub( idx.begin() , idx.end() );
 std::vector< MSKboundkeye > bk( idx.size() );
 std::vector< double > bl( idx.size() ) , bu( idx.size() );
 for( std::size_t k = 0 ; k < idx.size() ; ++k ) {
  bl[ k ] = sd[ k ][ 0 ];
  bu[ k ] = sd[ k ][ 1 ];
  bk[ k ] = bound_key( bl[ k ] , bu[ k ] );
  bl[ k ] = msk_side( bl[ k ] );
  bu[ k ] = msk_side( bu[ k ] );
  }

 check( MSK_putconboundlist( task , sub.size() , sub.data() , bk.data() ,
			     bl.data() , bu.data() ) , "put_con_bounds" );
 }

/*--------------------------------------------------------------------------*/

MSKvariabletypee MOSEKMILPSolver::var_type( const ColVariable * var ) const
{
 return( ( var->is_integer() && ( ! relax_int_vars ) ) ? MSK_VAR_TYPE_INT
	                                               : MSK_VAR_TYPE_CONT );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::link_log( void )
{
 MSK_unlinkfuncfromtaskstream( task , MSK_STREAM_LOG );

 if( ! f_log_file.empty() )
  check( MSK_linkfiletotaskstream( task , MSK_STREAM_LOG ,
				   f_log_file.c_str() , 0 ) , "link_log" );
 else
  if( log_verbosity > 0 )
   check( MSK_linkfunctotaskstream( task , MSK_STREAM_LOG , nullptr ,
				    & MOSEKMILPSolver_print ) , "link_log" );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::generate_qobj_hessian( void )
{
 q_hessian.assign( numcols , {} );
 q_hessian_nnz = 0;
 f_hessian_full = true;
 f_hessian_dirty.clear();

 // the diagonal first, so that each column is born ordered, then the terms
 // x_i x_j, i != j, that MILPSolver keeps in the three parallel vectors;
 // the objective c' x + sum_j q_j x_j^2 + sum_k ndq_k x_i x_j is
 // c' x + 1/2 x' Q x with Q_jj = 2 q_j and Q_ij = Q_ji = ndq_k
 for( int j = 0 ; j < numcols ; ++j )
  if( ( j < int( q_objective.size() ) ) && ( q_objective[ j ] != 0 ) ) {
   q_hessian[ j ].emplace_back( j , 2 * q_objective[ j ] );
   ++q_hessian_nnz;
   }

 for( Index k = 0 ; k < ndq_objective.size() ; ++k )
  add_to_hessian( ndq_rowind[ k ] , ndq_colind[ k ] , ndq_objective[ k ] );

 f_hessian_changed = true;

 }  // end( MOSEKMILPSolver::generate_qobj_hessian )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_to_hessian( int i , int j , double delta )
{
 if( delta == 0 )
  return;

 if( i < j )
  std::swap( i , j );

 auto & col = q_hessian[ j ];
 auto it = std::lower_bound( col.begin() , col.end() , i ,
                             []( const auto & e , int r ) {
                              return( e.first < r );
                              } );

 if( ( it != col.end() ) && ( it->first == i ) ) {
  it->second += delta;
  if( it->second == 0 ) {  // the term is gone
   col.erase( it );
   --q_hessian_nnz;
   }
  }
 else {
  col.emplace( it , i , delta );
  ++q_hessian_nnz;
  }

 mark_hessian( i , j );

 }  // end( MOSEKMILPSolver::add_to_hessian )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::add_to_diagonal( int j , double delta )
{
 if( delta == 0 )
  return;
 double old = 0;
 const auto & col = q_hessian[ j ];
 auto it = std::lower_bound( col.begin() , col.end() , j ,
                             []( const auto & e , int r ) {
                              return( e.first < r ); } );
 if( ( it != col.end() ) && ( it->first == j ) )
  old = it->second;
 // a sum that brings the entry back to 0 up to the rounding is 0: a residue
 // on a singular Hessian is enough for MOSEK to refuse the objective as not
 // convex
 double value = old + delta;
 if( std::abs( value ) <= 64 * std::numeric_limits< double >::epsilon() *
                          std::max( std::abs( old ) , std::abs( delta ) ) )
  value = 0;
 set_hessian( j , j , value );

 }  // end( MOSEKMILPSolver::add_to_diagonal )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::set_hessian( int i , int j , double value )
{
 if( i < j )
  std::swap( i , j );

 auto & col = q_hessian[ j ];
 auto it = std::lower_bound( col.begin() , col.end() , i ,
                             []( const auto & e , int r ) {
                              return( e.first < r );
                              } );

 // an entry that keeps its value, absence being zero, changes nothing
 if( ( it != col.end() ) && ( it->first == i ) ) {
  if( it->second == value )
   return;
  if( value == 0 ) {
   col.erase( it );
   --q_hessian_nnz;
   }
  else
   it->second = value;
  }
 else {
  if( value == 0 )
   return;
  col.emplace( it , i , value );
  ++q_hessian_nnz;
  }

 mark_hessian( i , j );

 }  // end( MOSEKMILPSolver::set_hessian )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::mark_hessian( int i , int j )
{
 // with tau the quadratic part is its cone [see f_tau], also once the
 // ConeConstraint are gone: a diagonal term is changed in place, a column
 // out of the support entering it [see add_to_tau()], and an off-diagonal
 // one is refused with ConeConstraint and has the problem loaded again,
 // with no tau, without them; with ConeConstraint and no tau the problem
 // is loaded again, an off-diagonal term being refused there
 if( f_tau >= 0 ) {
  if( i != j ) {
   if( has_cones() )
    throw( std::invalid_argument( "MOSEKMILPSolver::mark_hessian: a "
     "non-diagonal quadratic Objective together with ConeConstraint is not "
     "supported by MOSEK" ) );
   f_reset = true;
   }
  else {
   if( ( j >= 0 ) && ( j < int( f_tau_pos.size() ) ) &&
       ( f_tau_pos[ j ] < 0 ) )
    add_to_tau( j );
   if( ( j < 0 ) || ( j >= int( f_tau_pos.size() ) ) ||
       ( f_tau_pos[ j ] < 0 ) )
    f_reset = true;
   }
  }
 else
  if( has_cones() )
   f_reset = true;

 f_hessian_changed = true;
 if( f_hessian_full )
  return;

 // past a few entries, the whole Hessian is given in one call
 if( f_hessian_dirty.size() >= MaxHessianDirty ) {
  f_hessian_full = true;
  f_hessian_dirty.clear();
  return;
  }

 f_hessian_dirty.emplace_back( i , j );
 }

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::zero_hessian_vars( std::vector< int > idx )
{
 if( idx.empty() || ( q_hessian_nnz == 0 ) )
  return;

 std::sort( idx.begin() , idx.end() );
 idx.erase( std::unique( idx.begin() , idx.end() ) , idx.end() );

 // the column of each index goes whole but for its diagonal entry, its
 // row is found in the columns before it
 for( int j = 0 ; j < int( q_hessian.size() ) ; ++j ) {
  auto & col = q_hessian[ j ];
  if( col.empty() )
   continue;
  const bool all = std::binary_search( idx.begin() , idx.end() , j );
  if( ( ! all ) && ( col.back().first < idx.front() ) )
   continue;
  std::size_t w = 0;
  for( std::size_t r = 0 ; r < col.size() ; ++r )
   if( ( col[ r ].first != j ) &&
       ( all ||
         std::binary_search( idx.begin() , idx.end() , col[ r ].first ) ) ) {
    mark_hessian( col[ r ].first , j );
    --q_hessian_nnz;
    }
   else
    col[ w++ ] = col[ r ];
  col.resize( w );
  }

 }  // end( MOSEKMILPSolver::zero_hessian_vars )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::remove_hessian_columns( const std::vector< int > & del )
{
 if( del.empty() )
  return;

 // the number of elements of del smaller than i, and whether i is in it
 const auto below = [ & del ]( int i ) {
  return( int( std::lower_bound( del.begin() , del.end() , i ) -
               del.begin() ) );
  };
 const auto gone = [ & del , & below ]( int i ) {
  const auto b = below( i );
  return( ( b < int( del.size() ) ) && ( del[ b ] == i ) );
  };

 // the terms of the removed columns go with them, those of their rows are
 // found in the columns before them, and every other index moves back by
 // as many removed ones as come before it; MOSEK does the same on its own
 // copy, which therefore needs not be given again
 std::size_t w = 0 , d = 0;
 for( std::size_t j = 0 ; j < q_hessian.size() ; ++j ) {
  auto & col = q_hessian[ j ];
  if( ( d < del.size() ) && ( int( j ) == del[ d ] ) ) {
   q_hessian_nnz -= col.size();
   ++d;
   continue;
   }
  if( ( ! col.empty() ) && ( col.back().first >= del.front() ) ) {
   std::size_t cw = 0;
   for( std::size_t r = 0 ; r < col.size() ; ++r ) {
    const int i = col[ r ].first;
    const int b = below( i );
    if( ( b < int( del.size() ) ) && ( del[ b ] == i ) ) {
     --q_hessian_nnz;
     continue;
     }
    col[ cw ].first = i - b;
    col[ cw++ ].second = col[ r ].second;
    }
   col.resize( cw );
   }
  if( w != j )
   q_hessian[ w ] = std::move( col );
  ++w;
  }
 q_hessian.resize( w );

 // the entries still to be given follow the columns
 if( ! f_hessian_full ) {
  std::erase_if( f_hessian_dirty ,
                 [ & gone ]( const std::pair< int , int > & e ) {
                  return( gone( e.first ) || gone( e.second ) );
                  } );
  for( auto & e : f_hessian_dirty ) {
   e.first -= below( e.first );
   e.second -= below( e.second );
   }
  }

 }  // end( MOSEKMILPSolver::remove_hessian_columns )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::pass_hessian( void )
{
 if( ! f_hessian_changed )
  return;

 f_hessian_changed = false;

 if( f_tau >= 0 ) {
  f_hessian_full = false;
  f_hessian_dirty.clear();
  pass_tau();
  return;
  }

 // a few changed entries are given one by one, with their present value,
 // zero for one that is gone
 if( ! f_hessian_full ) {
  std::sort( f_hessian_dirty.begin() , f_hessian_dirty.end() );
  f_hessian_dirty.erase( std::unique( f_hessian_dirty.begin() ,
				      f_hessian_dirty.end() ) ,
			 f_hessian_dirty.end() );
  for( const auto & [ i , j ] : f_hessian_dirty ) {
   const auto & col = q_hessian[ j ];
   auto it = std::lower_bound( col.begin() , col.end() , i ,
                               []( const auto & e , int r ) {
                                return( e.first < r );
                                } );
   const double v = ( ( it != col.end() ) && ( it->first == i ) )
                    ? it->second : 0;
   check( MSK_putqobjij( task , i , j , v ) , "pass_hessian" );
   }
  f_hessian_dirty.clear();
  return;
  }

 f_hessian_full = false;
 f_hessian_dirty.clear();

 // MOSEK wants the triplets of the lower triangle, which is what q_hessian
 // holds column by column
 std::vector< MSKint32t > subi , subj;
 std::vector< double > val;
 subi.reserve( q_hessian_nnz );
 subj.reserve( q_hessian_nnz );
 val.reserve( q_hessian_nnz );

 for( int j = 0 ; j < int( q_hessian.size() ) ; ++j )
  for( const auto & e : q_hessian[ j ] ) {
   subi.push_back( e.first );
   subj.push_back( j );
   val.push_back( e.second );
   }

 check( MSK_putqobj( task , val.size() , subi.data() , subj.data() ,
		     val.data() ) , "pass_hessian" );

 }  // end( MOSEKMILPSolver::pass_hessian )

/*--------------------------------------------------------------------------*/

void MOSEKMILPSolver::change_obj_costs( std::vector< int > & idx ,
                                        std::vector< double > & val ,
                                        bool add , bool removal )
{
 if( idx.empty() )
  return;

 // a column named more than once takes the sum of its deltas if they are
 // added to the old cost, and the last value otherwise
 std::vector< Index > perm( idx.size() );
 std::iota( perm.begin() , perm.end() , 0 );
 std::stable_sort( perm.begin() , perm.end() ,
                   [ & idx ]( Index a , Index b ) {
                    return( idx[ a ] < idx[ b ] );
                    } );

 std::vector< MSKint32t > set;
 std::vector< double > nval;
 set.reserve( idx.size() );
 nval.reserve( idx.size() );
 for( auto p : perm )
  if( set.empty() || ( set.back() != idx[ p ] ) ) {
   set.push_back( idx[ p ] );
   nval.push_back( val[ p ] );
   }
  else
   if( add )
    nval.back() += val[ p ];
   else
    nval.back() = val[ p ];

 if( add ) {  // the old costs are read once for the whole set
  std::vector< double > old( set.size() );
  check( MSK_getclist( task , set.size() , set.data() , old.data() ) ,
	 "change_obj_costs" );
  for( Index k = 0 ; k < set.size() ; ++k ) {
   const double change = nval[ k ];
   double newval = old[ k ] + change;
   if( removal ) {
    const double scale = std::max( { 1.0 , std::abs( old[ k ] ) ,
                                    std::abs( change ) } );
    if( std::isfinite( newval ) &&
        ( std::abs( newval ) <= obj_removal_tol * scale ) )
     newval = 0.0;
    }
   nval[ k ] = newval;
   }
  }

 check( MSK_putclist( task , set.size() , set.data() , nval.data() ) ,
	"change_obj_costs" );

 }  // end( MOSEKMILPSolver::change_obj_costs )

/*--------------------------------------------------------------------------*/
/*---------------------- End File MOSEKMILPSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
