/*--------------------------------------------------------------------------*/
/*------------------------- File HiGHSMILPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the HiGHSMILPSolver class.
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

#include <cstring>
#include <cmath>
#include <utility>
#include <vector>
#include <map>
#include <mutex>
#include <numeric>
#include <algorithm>
#include <queue>
#include <system_error>
#include <thread>

#include <LinearFunction.h>

#include <QuadFunction.h>

#include "HiGHSMILPSolver.h"

#ifdef MILPSolver_DEBUG
 #define DEBUG_LOG( stuff ) std::cout << "[MILPSolver DEBUG] " << stuff
#else
 #define DEBUG_LOG( stuff )
#endif

#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( BOOST_PP_CAT( BOOST_PP_CAT( \
         BOOST_PP_CAT( HiGHS , HIGHS_VERSION_MAJOR ) , \
         HIGHS_VERSION_MINOR ) , HIGHS_VERSION_PATCH ) , _maps.h ) )

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

// whether the LP that HiGHS builds for IPX goes wrong on a row with no
// finite side, which it does up to 1.15.1 (ERGO-Code/HiGHS#3319) [see
// bind_free_rows()]
static constexpr bool ipx_misplaces_free_rows =
 ( ( HIGHS_VERSION_MAJOR * 1000 + HIGHS_VERSION_MINOR ) * 1000 +
   HIGHS_VERSION_PATCH ) <= 1015001;

/*--------------------------------------------------------------------------*/
/*-------------------------- FACTORY MANAGEMENT ----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( HiGHSMILPSolver );

/*--------------------------------------------------------------------------*/
/*----------------------------- FUNCTIONS ----------------------------------*/
/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver_callback( const int callback_type,
        const char* message,
        const HighsCallbackDataOut* data_out,
        HighsCallbackDataIn* data_in,
        void* user_callback_data )
{
 // just defer to the class method
 static_cast< HiGHSMILPSolver * >( user_callback_data
        )->callback( callback_type , data_out , data_in );

 return;
}

/*--------------------------------------------------------------------------*/

namespace {

/// erases from v the positions in del, sorted, in one pass
template< class V >
void erase_sorted( V & v , const std::vector< HighsInt > & del )
{
 std::size_t w = 0 , d = 0;
 for( std::size_t r = 0 ; r < v.size() ; ++r ) {
  if( ( d < del.size() ) && ( HighsInt( r ) == del[ d ] ) ) {
   ++d;
   continue;
   }
  if( w != r )
   v[ w ] = std::move( v[ r ] );
  ++w;
  }
 v.resize( w );
 }

/// the number of elements of the sorted del that are smaller than i
HighsInt below( const std::vector< HighsInt > & del , HighsInt i )
{
 return( HighsInt( std::lower_bound( del.begin() , del.end() , i ) -
                   del.begin() ) );
 }

/// the continuous model of a Highs instance, by columns, with the lower
/// triangle of its Hessian
struct HiGHSModel {
 HighsInt nc = 0 , nr = 0 , nnz = 0 , qnnz = 0 , sense = 1;
 double offset = 0 , inf = 0;
 std::vector< double > cost , lower , upper , rlower , rupper , value ,
                       qvalue;
 std::vector< HighsInt > start , index , qstart , qindex , integrality;
 };

/// reads the model of highs in M, false if it cannot
bool get_model( void * highs , HiGHSModel & M )
{
 M.nc = Highs_getNumCol( highs );
 M.nr = Highs_getNumRow( highs );
 M.nnz = Highs_getNumNz( highs );
 M.qnnz = Highs_getHessianNumNz( highs );
 M.inf = Highs_getInfinity( highs );
 M.cost.resize( M.nc );
 M.lower.resize( M.nc );
 M.upper.resize( M.nc );
 M.rlower.resize( M.nr );
 M.rupper.resize( M.nr );
 M.start.resize( M.nc + 1 );
 M.index.resize( M.nnz );
 M.value.resize( M.nnz );
 M.qstart.resize( M.nc + 1 , 0 );
 M.qindex.resize( M.qnnz );
 M.qvalue.resize( M.qnnz );
 M.integrality.resize( M.nc );
 return( Highs_getModel( highs , kHighsMatrixFormatColwise ,
                         kHighsHessianFormatTriangular , & M.nc , & M.nr ,
                         & M.nnz , & M.qnnz , & M.sense , & M.offset ,
                         M.cost.data() , M.lower.data() , M.upper.data() ,
                         M.rlower.data() , M.rupper.data() ,
                         M.start.data() , M.index.data() , M.value.data() ,
                         M.qstart.data() , M.qindex.data() ,
                         M.qvalue.data() , M.integrality.data() )
         != kHighsStatusError );
 }

/// solves the LP of M with the given costs, columns and rows on a Highs of
/// its own, writing its solution in x; returns its model status
HighsInt solve_lp( const HiGHSModel & M , HighsInt nr ,
                   const std::vector< double > & cost ,
                   const std::vector< double > & lower ,
                   const std::vector< double > & upper ,
                   const std::vector< double > & rlower ,
                   const std::vector< double > & rupper ,
                   const std::vector< HighsInt > & start ,
                   const std::vector< HighsInt > & index ,
                   const std::vector< double > & value ,
                   std::vector< double > & x )
{
 auto lp = Highs_create();
 Highs_setBoolOptionValue( lp , "output_flag" , 0 );
 HighsInt status = kHighsModelStatusNotset;
 if( Highs_passLp( lp , M.nc , nr , HighsInt( index.size() ) ,
                   kHighsMatrixFormatColwise , M.sense , 0 , cost.data() ,
                   lower.data() , upper.data() , rlower.data() ,
                   rupper.data() , start.data() , index.data() ,
                   value.data() ) != kHighsStatusError ) {
  Highs_run( lp );
  status = Highs_getModelStatus( lp );
  x.assign( M.nc , 0 );
  if( status == kHighsModelStatusOptimal ) {
   std::vector< double > xd( M.nc ) , rv( nr ) , rd( nr );
   Highs_getSolution( lp , x.data() , xd.data() , rv.data() , rd.data() );
   }
  }
 Highs_destroy( lp );
 return( status );
 }

/// 1 if the rows and the bounds of M admit a point, 0 if they do not, -1 if
/// HiGHS cannot tell
int feasible_point( const HiGHSModel & M )
{
 std::vector< double > x;
 const auto status = solve_lp( M , M.nr , std::vector< double >( M.nc , 0 ) ,
                               M.lower , M.upper , M.rlower , M.rupper ,
                               M.start , M.index , M.value , x );
 if( ( status == kHighsModelStatusOptimal ) ||
     ( status == kHighsModelStatusModelEmpty ) )
  return( 1 );
 return( status == kHighsModelStatusInfeasible ? 0 : -1 );
 }

/// true if M has a direction of recession d along which its objective
/// decreases, with H d = 0: the solution of the LP min c' d : H d = 0, d
/// in the cone of the finite bounds and sides, - 1 <= d <= 1, checked on
/// M [see HiGHSMILPSolver]
bool descent_ray( const HiGHSModel & M )
{
 if( M.nc == 0 )
  return( false );

 const double inf = M.inf;
 std::vector< double > lower( M.nc ) , upper( M.nc );
 for( HighsInt j = 0 ; j < M.nc ; ++j ) {
  lower[ j ] = ( M.lower[ j ] > - inf ) ? 0 : -1;
  upper[ j ] = ( M.upper[ j ] < inf ) ? 0 : 1;
  }

 // the entries of column j of H, from its lower triangle
 std::vector< std::vector< std::pair< HighsInt , double > > > hcol( M.nc );
 for( HighsInt j = 0 ; j < M.nc ; ++j )
  for( HighsInt k = M.qstart[ j ] ; k < M.qstart[ j + 1 ] ; ++k ) {
   const HighsInt i = M.qindex[ k ];
   hcol[ j ].emplace_back( i , M.qvalue[ k ] );
   if( i != j )
    hcol[ i ].emplace_back( j , M.qvalue[ k ] );
   }

 // the rows of M, then H d = 0 on the rows of H that are not empty
 std::vector< HighsInt > hrow( M.nc , -1 );
 HighsInt nr = M.nr;
 for( HighsInt j = 0 ; j < M.nc ; ++j )
  for( auto & [ i , v ] : hcol[ j ] )
   if( hrow[ i ] < 0 )
    hrow[ i ] = nr++;
 std::vector< double > rlower( nr , 0 ) , rupper( nr , 0 );
 for( HighsInt i = 0 ; i < M.nr ; ++i ) {
  rlower[ i ] = ( M.rlower[ i ] > - inf ) ? 0 : - inf;
  rupper[ i ] = ( M.rupper[ i ] < inf ) ? 0 : inf;
  }
 std::vector< HighsInt > start( M.nc + 1 , 0 ) , index;
 std::vector< double > value;
 for( HighsInt j = 0 ; j < M.nc ; ++j ) {
  for( HighsInt k = M.start[ j ] ; k < M.start[ j + 1 ] ; ++k ) {
   index.push_back( M.index[ k ] );
   value.push_back( M.value[ k ] );
   }
  for( auto & [ i , v ] : hcol[ j ] ) {
   index.push_back( hrow[ i ] );
   value.push_back( v );
   }
  start[ j + 1 ] = index.size();
  }

 std::vector< double > d;
 if( solve_lp( M , nr , M.cost , lower , upper , rlower , rupper , start ,
               index , value , d ) != kHighsModelStatusOptimal )
  return( false );

 // the check of d, scaled to unit infinity norm, on M
 static constexpr double tol = 1e-7;
 double dn = 0 , cn = 1 , hn = 1 , cd = 0;
 for( HighsInt j = 0 ; j < M.nc ; ++j ) {
  dn = std::max( dn , std::abs( d[ j ] ) );
  cn = std::max( cn , std::abs( M.cost[ j ] ) );
  }
 if( dn <= tol )
  return( false );
 for( HighsInt j = 0 ; j < M.nc ; ++j ) {
  d[ j ] /= dn;
  cd += M.cost[ j ] * d[ j ];
  if( ( ( M.lower[ j ] > - inf ) && ( d[ j ] < - tol ) ) ||
      ( ( M.upper[ j ] < inf ) && ( d[ j ] > tol ) ) )
   return( false );
  }
 if( M.sense * cd >= - tol * cn )
  return( false );
 std::vector< double > Ad( M.nr , 0 ) , Hd( M.nc , 0 );
 for( HighsInt j = 0 ; j < M.nc ; ++j ) {
  for( HighsInt k = M.start[ j ] ; k < M.start[ j + 1 ] ; ++k )
   Ad[ M.index[ k ] ] += M.value[ k ] * d[ j ];
  for( auto & [ i , v ] : hcol[ j ] ) {
   Hd[ i ] += v * d[ j ];
   hn = std::max( hn , std::abs( v ) );
   }
  }
 for( HighsInt i = 0 ; i < M.nr ; ++i )
  if( ( ( M.rlower[ i ] > - inf ) && ( Ad[ i ] < - tol ) ) ||
      ( ( M.rupper[ i ] < inf ) && ( Ad[ i ] > tol ) ) )
   return( false );
 const double htol = 1e-9 * hn * std::sqrt( double( M.nc ) );
 return( std::all_of( Hd.begin() , Hd.end() ,
                      [ htol ]( double h ) { return( std::abs( h ) <= htol ); }
                      ) );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

HiGHSMILPSolver::HiGHSMILPSolver( void ) :
 MILPRelaxationSolver() , highs( nullptr ) , f_callback_set( false ) ,
 UpCutOff( Inf< double >() ) , LwCutOff( - Inf< double >() ) ,
 n_free_slacks( 0 )
{
 // Create a Highs instance
 highs = Highs_create();

 // Set default HiGHS log to 0
 Highs_setBoolOptionValue( highs , "output_flag" , 0 );
 }

/*--------------------------------------------------------------------------*/

HiGHSMILPSolver::~HiGHSMILPSolver()
{
 for( auto el : v_ConfigDB )
  delete el;

 Highs_destroy(highs);

 // Free auxiliary structures
 q_hessian.clear();
 q_hessian_nnz = 0;
 f_hessian_changed = false;
 }

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( 0 );

 f_cert.ready = false;
 f_cert_answer = 0;

 Highs_clearModel(highs);
 n_free_slacks = 0;
 f_free_ranged.clear();
 f_colname.clear();
 f_rowname.clear();
 f_names_given = false;
 f_incumbent.clear();
 col_cost.clear();
 q_hessian.clear();
 q_hessian_nnz = 0;
 f_hessian_changed = false;
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::load_problem( void )
{
 MILPSolver::load_problem();

 f_cert.ready = false;
 f_cert_answer = 0;

 q_hessian.clear();
 q_hessian_nnz = 0;
 f_hessian_changed = false;

 int model_status = Highs_getModelStatus( highs );
 if( model_status == kHighsModelStatusModelEmpty )
  Highs_clearModel(highs);

 // the model passed below replaces the one with the slacks, if any
 n_free_slacks = 0;
 f_free_ranged.clear();

 std::vector< double > highs_lb = lb;
 std::vector< double > highs_ub = ub;
 std::vector< double > highs_rhs = rhs;
 std::vector< int > highs_xctype( numcols );

 for( int i = 0 ; i < numcols ; ++i ) {
  // check LB/UB
  if( highs_lb[ i ] == -Inf< double >() )
   highs_lb[ i ] = -kHighsInf;
  if( highs_ub[ i ] == Inf< double >() )
   highs_ub[ i ] = kHighsInf;

  //check xctype
  switch( xctype[ i ] ) {
    case( 'C' ): highs_xctype[ i ] = kHighsVarTypeContinuous;
                break;
    case( 'B' ):
    case( 'I' ): highs_xctype[ i ] = kHighsVarTypeInteger;
                break;
    case( 'S' ): highs_xctype[ i ] = kHighsVarTypeSemiContinuous;
                break;
    case( 'N' ): highs_xctype[ i ] = kHighsVarTypeSemiInteger;
                break;
    default:
     throw( std::runtime_error(
                "HiGHSMILPSolver::load_problem: xctype[" +
                std::to_string( i ) + "] not a valid type" ) );
     break;
   }
  }

 /** An array of length at least numrows containing the lefthand side value
  * for each constraint in the constraint matrix. */
 std::vector< double > highs_lhs( numrows );

 /** Due to HiGHS method (it doesn't use rowsense but always set lhs and rhs),
  *  we have to properly set rhs and lhs of each row before of passing them to
  *  the model. */
 for( int i = 0 ; i < numrows ; ++i) {
  switch( sense[ i ] ) {
    case( 'L' ): highs_lhs[ i ] = -kHighsInf;
              break;
    case( 'G' ): highs_lhs[ i ] = highs_rhs[ i ];
              highs_rhs[ i ] = kHighsInf;
              break;
    case( 'E' ): highs_lhs[ i ] = highs_rhs[ i ];
              break;
    case( 'R' ):
              if( rngval [ i ] > 0 ) {
                highs_lhs[ i ] = highs_rhs[ i ];
                highs_rhs[ i ] = highs_lhs[ i ] + rngval [ i ];
              }
              else
                highs_lhs[ i ] = highs_rhs[ i ] + rngval [ i ];
              break;
  }
 }
 
 bool is_mip = std::any_of( xctype.begin() ,
                           xctype.end() ,
                           []( char c ) { return( c == 'B' || c == 'I' || 
                                                c == 'N' ); } );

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

 // HiGHS cannot solve quadratically-constrained models: bail out here with a
 // clear message. This MUST come before Highs_passLp(): when quadratic
 // constraints are present MILPSolver stores the coefficient matrix row-wise
 // (matbeg has numrows+1 entries), so feeding it to Highs_passLp() with the
 // column-wise format declared below would misread it and fail with a cryptic
 // "duplicate index" error instead of this explanation.
 if( is_qcp )
  refuse< std::runtime_error >( quad_rows_refusal() );

 // HiGHS uses different function to instantiate a model based on
 // his type
 int status;
 if( ! is_mip ) { // LP or QP problem
  status = Highs_passLp( highs , numcols , numrows ,
                        matval.size() , kHighsMatrixFormatColwise , objsense ,
                        0.0 , objective.data() , highs_lb.data() , 
                        highs_ub.data() , highs_lhs.data() , highs_rhs.data() ,
                        matbeg.data() , matind.data() , matval.data()
                        );

  if( status == kHighsStatusError )
    throw( std::runtime_error(
               "HiGHSMILPSolver::load_problem: "
               "Highs_passLp returned with kHighsStatus " +
			      std::to_string( status ) ) );
  }
 else{ // MIP problem
  status = Highs_passMip( highs , numcols , numrows ,
                          matval.size() , kHighsMatrixFormatColwise ,
                          objsense ,
                          0.0 , objective.data() , highs_lb.data() , 
                          highs_ub.data() , highs_lhs.data() ,
                          highs_rhs.data() ,
                          matbeg.data() , matind.data() , matval.data() , 
                          highs_xctype.data() 
                          );

  if( status == kHighsStatusError )
    throw( std::runtime_error(
               "HiGHSMILPSolver::load_problem: "
               "Highs_passMip returned with kHighsStatus " +
			      std::to_string( status ) ) );
 }
 
 // the costs that HiGHS has, before the base representation goes
 col_cost.assign( objective.begin() , objective.end() );
 col_cost.resize( numcols , 0 );

 if( is_sqp || is_qp ) { // QP problem, the Hessian matrix need to be added

  generate_qobj_hessian();
  pass_hessian( "load_problem" );
  }
 else
  q_hessian.assign( numcols , {} );

 if( is_qcp )
  throw( std::runtime_error(
             "HiGHSMILPSolver::load_problem: "
             "HiGHS cannot solve QCP models" ) );

 // the names are kept for when a model is written [see f_colname]
 f_colname.clear();
 f_rowname.clear();
 f_names_given = false;
 if( use_custom_names ) {
  f_colname.reserve( numcols );
  for( int j = 0 ; j < numcols ; ++j ) {
   f_colname.emplace_back( colname[ j ] );
   colname[ j ] = nullptr;
   }
  f_rowname.reserve( numrows );
  for( int i = 0 ; i < numrows ; ++i ) {
   f_rowname.emplace_back( rowname[ i ] );
   rowname[ i ] = nullptr;
   }
  }

 f_passed_whole = true;
 f_incumbent.clear();

 // the base representation isn't needed anymore
 MILPSolver::clear_problem( 15 );

 }  // end( HiGHSMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

double HiGHSMILPSolver::get_problem_lb( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_lb( var );
 if( b == -Inf< double >() )
  b = -kHighsInf;

 return( b );
 }

/*--------------------------------------------------------------------------*/

double HiGHSMILPSolver::get_problem_ub( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_ub( var );
 if( b == Inf< double >() )
  b = kHighsInf;

 return( b );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > HiGHSMILPSolver::get_problem_bounds(
					      const ColVariable & var ) const
{
 auto ret = MILPSolver::get_problem_bounds( var );
 if( ret[ 0 ] == -Inf< double >() )
  ret[ 0 ] = -kHighsInf;
 if( ret[ 1 ] == Inf< double >() )
  ret[ 1 ] = kHighsInf;

 return( ret );
 }

/*--------------------------------------------------------------------------*/

// HiGHS keeps one scheduler of threads per calling thread, sized by the first
// run on that thread, and refuses any later run on it whose "threads" option
// says otherwise; since a thread may run several HiGHSMILPSolver with
// different values of it, its scheduler is sized again whenever this happens.
// Nobody else can be running on the scheduler of this thread, as its runs are
// the ones of this thread.
//
// The scheduler creates its threads with std::thread at the first run, and
// one that cannot be created (the process or its user at its limit of
// threads or of address space, as on a machine under heavy load) throws
// std::system_error: if it is the first, the exception leaves Highs_run()
// with no scheduler left behind, but if some have been created before it
// HiGHS cannot give them back and std::terminate() ends the process. So,
// before a scheduler is created, as many threads as it needs are created and
// given back here, and if they cannot be the run is made on one thread,
// which needs none, as it is made again if the scheduler throws all the
// same (as when other threads of the process or of the user have taken in
// between what was left); "threads" is then given back, and the next run
// is made on one thread too without any thread created, as many having
// failed once [see MILPSolver::can_create_threads()].

static thread_local HighsInt highs_scheduler_threads = -1;  // -1 = not started

// the threads of a scheduler of HiGHS with the given value of "threads",
// the calling thread being the first of them, as initialize_scheduler() of
// HiGHS sizes it [see MILPSolver::can_create_threads()]

static int scheduler_threads( HighsInt threads )
{
 return( threads ? int( threads ) :
	 int( ( std::thread::hardware_concurrency() + 1 ) / 2 ) );
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::run_highs( void )
{
 // time_limit is dblMaxTime, the limit of the whole compute(): each run is
 // given what is left of it [see MILPSolver::time_left()], and the option
 // gets its value back after, also if the run throws
 const auto run = [ this ] {
  double own = Inf< double >();
  Highs_getDoubleOptionValue( highs , "time_limit" , & own );
  const double limit = time_left( own );
  if( limit < own )
   Highs_setDoubleOptionValue( highs , "time_limit" , limit );
  HighsInt st;
  try {
   st = timed( ePhaseSolve , [ this ] { return( Highs_run( highs ) ); } );
   }
  catch( ... ) {
   if( limit < own )
    Highs_setDoubleOptionValue( highs , "time_limit" , own );
   throw;
   }
  if( limit < own )
   Highs_setDoubleOptionValue( highs , "time_limit" , own );
  return( st );
  };

 HighsInt threads;
 Highs_getIntOptionValue( highs , "threads" , & threads );

 bool one = ( threads != 1 ) && ( threads != highs_scheduler_threads ) &&
            ( ! can_create_threads( scheduler_threads( threads ) ) );
 HighsInt status;
 for( ; ; ) {
  if( one )
   Highs_setIntOptionValue( highs , "threads" , 1 );
  const HighsInt size = one ? 1 : threads;
  if( size != highs_scheduler_threads ) {
   if( highs_scheduler_threads >= 0 )
    Highs_resetGlobalScheduler( 1 );
   highs_scheduler_threads = size;
   }

  try {
   status = run();
   }
  catch( const std::system_error & ) {
   if( ( ! one ) && ( threads != 1 ) ) {
    one = true;
    continue;
    }
   Highs_setIntOptionValue( highs , "threads" , threads );
   throw;  // no fewer threads to ask for [see MILPSolver::compute()]
   }
  catch( ... ) {  // say, std::bad_alloc: "threads" is given back all the same
   if( one )
    Highs_setIntOptionValue( highs , "threads" , threads );
   throw;
   }
  break;
  }

 if( one )
  Highs_setIntOptionValue( highs , "threads" , threads );

 // an exception of the callback, kept there, is thrown again here
 if( f_cb_failed.exchange( false ) )
  std::rethrow_exception( std::exchange( f_cb_exception , nullptr ) );

 // the iterations of the run, of every algorithm it has used
 for( const char * info : { "simplex_iteration_count" ,
			    "ipm_iteration_count" ,
			    "crossover_iteration_count" ,
			    "qp_iteration_count" } ) {
  HighsInt it = 0;
  if( ( Highs_getIntInfoValue( highs , info , & it ) == kHighsStatusOk ) &&
      ( it > 0 ) )
   elapsed_iter += it;
  }

 return( status );

 }  // end( HiGHSMILPSolver::run_highs )

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::run_primal_simplex( void )
{
 std::array< char , kHighsMaximumStringLength > solver = {};
 Highs_getStringOptionValue( highs , "solver" , solver.data() );
 std::array< char , kHighsMaximumStringLength > presolve = {};
 Highs_getStringOptionValue( highs , "presolve" , presolve.data() );
 HighsInt strategy = 0;
 Highs_getIntOptionValue( highs , "simplex_strategy" , & strategy );

 Highs_clearSolver( highs );
 Highs_setStringOptionValue( highs , "solver" , "simplex" );
 Highs_setIntOptionValue( highs , "simplex_strategy" , 4 );  // primal
 Highs_setStringOptionValue( highs , "presolve" , "off" );

 if( run_highs() == kHighsStatusError )
  std::cerr << "WARNING: An unmanaged error occurred during the execution "
               "of HiGHS_run with the primal simplex" << std::endl;

 Highs_setStringOptionValue( highs , "solver" , solver.data() );
 Highs_setIntOptionValue( highs , "simplex_strategy" , strategy );
 Highs_setStringOptionValue( highs , "presolve" , presolve.data() );

 return( Highs_getModelStatus( highs ) );

 }  // end( HiGHSMILPSolver::run_primal_simplex )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::reload_on_modification( void )
{
 return( free_rows_bound() );

 }  // end( HiGHSMILPSolver::reload_on_modification )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::give_names( void )
{
 const auto nc = std::min( HighsInt( f_colname.size() ) ,
                           Highs_getNumCol( highs ) );
 for( HighsInt j = 0 ; j < nc ; ++j )
  if( f_colname[ j ] )
   Highs_passColName( highs , j , f_colname[ j ].get() );

 const auto nr = std::min( HighsInt( f_rowname.size() ) ,
                           Highs_getNumRow( highs ) );
 for( HighsInt i = 0 ; i < nr ; ++i )
  if( f_rowname[ i ] )
   Highs_passRowName( highs , i , f_rowname[ i ].get() );

 f_names_given = f_names_given || nc || nr;
 f_colname.clear();
 f_rowname.clear();

 }  // end( HiGHSMILPSolver::give_names )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::pass_model_again( void )
{
 HiGHSModel M;
 if( ! get_model( highs , M ) )
  throw( std::runtime_error( "HiGHSMILPSolver::pass_model_again: "
                             "Highs_getModel() failed" ) );

 // the names that HiGHS has go with its model, and are taken back
 if( f_names_given ) {
  std::array< char , kHighsMaximumStringLength > buf = {};
  const auto take = [ & ]( auto get , HighsInt n , auto & names ) {
   names.clear();
   names.reserve( n );
   for( HighsInt k = 0 ; k < n ; ++k ) {
    std::unique_ptr< char[] > name;
    if( ( get( highs , k , buf.data() ) != kHighsStatusError ) && buf[ 0 ] )
     name.reset( strcpy( new char[ std::strlen( buf.data() ) + 1 ] ,
                         buf.data() ) );
    names.push_back( std::move( name ) );
    }
   };
  take( Highs_getColName , M.nc , f_colname );
  take( Highs_getRowName , M.nr , f_rowname );
  f_names_given = false;
  }

 // an LP [see ipm_on_lp()], with neither a Hessian nor integer columns
 if( Highs_passModel( highs , M.nc , M.nr , M.nnz , 0 ,
                      kHighsMatrixFormatColwise ,
                      kHighsHessianFormatTriangular , M.sense , M.offset ,
                      M.cost.data() , M.lower.data() , M.upper.data() ,
                      M.rlower.data() , M.rupper.data() , M.start.data() ,
                      M.index.data() , M.value.data() , nullptr , nullptr ,
                      nullptr , nullptr ) == kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::pass_model_again: "
                             "Highs_passModel() failed" ) );

 }  // end( HiGHSMILPSolver::pass_model_again )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::ipm_on_lp( void )
{
 return( ( q_hessian_nnz == 0 ) && ipm_on_continuous() );

 }  // end( HiGHSMILPSolver::ipm_on_lp )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::ipm_on_continuous( void )
{
 if( int_vars > 0 )
  return( false );

 HighsInt centring = 0;
 Highs_getBoolOptionValue( highs , "run_centring" , & centring );
 if( centring )
  return( true );

 std::array< char , kHighsMaximumStringLength > solver_option = {};
 Highs_getStringOptionValue( highs , "solver" , solver_option.data() );
 const std::string solver( solver_option.data() );
 return( ( solver == "ipm" ) || ( solver == "ipx" ) || ( solver == "hipo" ) );

 }  // end( HiGHSMILPSolver::ipm_on_continuous )

/*--------------------------------------------------------------------------*/

State * HiGHSMILPSolver::get_State( void ) const
{
 HighsInt validity = 0;
 if( ( q_hessian_nnz > 0 ) ||
     ( Highs_getIntInfoValue( highs , "basis_validity" , & validity ) !=
       kHighsStatusOk ) || ( validity != kHighsBasisValidityValid ) )
  return( MILPSolver::get_State() );

 std::vector< HighsInt > cb( Highs_getNumCol( highs ) );
 std::vector< HighsInt > rb( Highs_getNumRow( highs ) );
 if( Highs_getBasis( highs , cb.data() , rb.data() ) != kHighsStatusOk )
  return( MILPSolver::get_State() );

 auto st = new MILPSolverState();
 st->solver = classname();
 st->col_stat.assign( cb.begin() , cb.end() );
 st->row_stat.assign( rb.begin() , rb.end() );
 get_col_bounds( *st );
 return( st );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::put_State( const State & state )
{
 auto st = dynamic_cast< const MILPSolverState * >( & state );
 if( ( ! st ) || ( st->solver != classname() ) )
  return;

 put_col_bounds( *st );
 f_col_basis.assign( st->col_stat.begin() , st->col_stat.end() );
 f_row_basis.assign( st->row_stat.begin() , st->row_stat.end() );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::put_State( State && state )
{
 put_State( static_cast< const State & >( state ) );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::restore_basis( void )
{
 auto cb = std::move( f_col_basis );
 auto rb = std::move( f_row_basis );
 f_col_basis.clear();
 f_row_basis.clear();

 if( cb.empty() || ( q_hessian_nnz > 0 ) ||
     ( HighsInt( cb.size() ) != Highs_getNumCol( highs ) ) ||
     ( HighsInt( rb.size() ) != Highs_getNumRow( highs ) ) )
  return;

 // a basis HiGHS refuses leaves it with its own, which is all there is to
 // do about it
 Highs_setBasis( highs , cb.data() , rb.data() );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::bind_free_rows( void )
{
 const HighsInt nrow = Highs_getNumRow( highs );
 if( nrow == 0 )
  return;

 std::vector< double > lower( nrow ) , upper( nrow );
 HighsInt got_row , got_nz;
 if( Highs_getRowsByRange( highs , 0 , nrow - 1 , & got_row , lower.data() ,
                           upper.data() , & got_nz , nullptr , nullptr ,
                           nullptr ) == kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::bind_free_rows: "
                             "Highs_getRowsByRange() failed" ) );

 // the number of entries of each row
 std::vector< HighsInt > start( nrow + 1 , 0 );
 if( got_nz > 0 ) {
  std::vector< HighsInt > index( got_nz );
  std::vector< double > value( got_nz );
  if( Highs_getRowsByRange( highs , 0 , nrow - 1 , & got_row ,
                            lower.data() , upper.data() , & got_nz ,
                            start.data() , index.data() , value.data() ) ==
      kHighsStatusError )
   throw( std::runtime_error( "HiGHSMILPSolver::bind_free_rows: "
                              "Highs_getRowsByRange() failed" ) );
  }
 start[ nrow ] = got_nz;

 // the test of HiGHS for a row that IPX drops; one with no entries gets the
 // sides -1 and 1, the others a slack
 std::vector< HighsInt > rows , empty;
 for( HighsInt i = 0 ; i < nrow ; ++i )
  if( ( lower[ i ] <= -kHighsInf ) && ( upper[ i ] >= kHighsInf ) )
   ( start[ i + 1 ] > start[ i ] ? rows : empty ).push_back( i );

 if( ! empty.empty() ) {
  const std::vector< double > lo( empty.size() , -1 ) , up( empty.size() , 1 );
  if( Highs_changeRowsBoundsBySet( highs , HighsInt( empty.size() ) ,
                                   empty.data() , lo.data() , up.data() ) ==
      kHighsStatusError )
   throw( std::runtime_error( "HiGHSMILPSolver::bind_free_rows: "
                              "unable to bound the empty free rows" ) );
  f_free_ranged.insert( f_free_ranged.end() , empty.begin() , empty.end() );
  }

 if( rows.empty() )
  return;

 const HighsInt n = rows.size();
 std::vector< double > cost( n , 0 ) , zero( n , 0 ) , one( n , 1 );
 std::vector< double > lb( n , -kHighsInf ) , ub( n , kHighsInf );
 std::vector< HighsInt > cstart( n );
 std::iota( cstart.begin() , cstart.end() , 0 );

 if( ( Highs_addCols( highs , n , cost.data() , lb.data() , ub.data() , n ,
                      cstart.data() , rows.data() , one.data() ) ==
       kHighsStatusError ) ||
     ( Highs_changeRowsBoundsBySet( highs , n , rows.data() , zero.data() ,
                                    zero.data() ) == kHighsStatusError ) )
  throw( std::runtime_error( "HiGHSMILPSolver::bind_free_rows: "
                             "unable to add the slacks of the free rows" ) );

 n_free_slacks += n;
 col_cost.resize( col_cost.size() + n , 0 );

 }  // end( HiGHSMILPSolver::bind_free_rows )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::write_model( const std::string & name )
{
 give_names();

 if( ! free_rows_bound() ) {
  Highs_writeModel( highs , name.c_str() );
  return;
  }

 HighsInt ncol = Highs_getNumCol( highs );
 HighsInt nrow = Highs_getNumRow( highs );
 HighsInt nnz = Highs_getNumNz( highs );
 HighsInt qnnz = Highs_getHessianNumNz( highs );
 HighsInt sense = 0;
 double offset = 0;
 std::vector< double > cost( ncol ) , lower( ncol ) , upper( ncol );
 std::vector< double > row_lower( nrow ) , row_upper( nrow );
 std::vector< HighsInt > start( ncol + 1 ) , index( nnz ) ,
                         integrality( ncol );
 std::vector< double > value( nnz );
 std::vector< HighsInt > q_start( ncol + 1 ) , q_index( qnnz );
 std::vector< double > q_value( qnnz );

 if( Highs_getModel( highs , kHighsMatrixFormatColwise ,
                     kHighsHessianFormatTriangular , & ncol , & nrow , & nnz ,
                     & qnnz , & sense , & offset , cost.data() ,
                     lower.data() , upper.data() , row_lower.data() ,
                     row_upper.data() , start.data() , index.data() ,
                     value.data() , q_start.data() , q_index.data() ,
                     q_value.data() , integrality.data() ) ==
     kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::write_model: "
                             "Highs_getModel() failed" ) );

 // the slacks are the last columns, one entry each, in the row they bind
 const HighsInt nblock = ncol - n_free_slacks;
 for( HighsInt j = nblock ; j < ncol ; ++j ) {
  row_lower[ index[ start[ j ] ] ] = -kHighsInf;
  row_upper[ index[ start[ j ] ] ] = kHighsInf;
  }

 // and the empty ones are free again
 for( const auto i : f_free_ranged )
  if( i < nrow ) {
   row_lower[ i ] = -kHighsInf;
   row_upper[ i ] = kHighsInf;
   }

 const HighsInt nnz_block = start[ nblock ];
 const HighsInt qnnz_block = qnnz ? q_start[ nblock ] : 0;

 auto copy = Highs_create();
 Highs_setBoolOptionValue( copy , "output_flag" , 0 );
 auto status = Highs_passModel( copy , nblock , nrow , nnz_block ,
                                qnnz_block , kHighsMatrixFormatColwise ,
                                kHighsHessianFormatTriangular , sense ,
                                offset , cost.data() , lower.data() ,
                                upper.data() , row_lower.data() ,
                                row_upper.data() , start.data() ,
                                index.data() , value.data() ,
                                qnnz_block ? q_start.data() : nullptr ,
                                qnnz_block ? q_index.data() : nullptr ,
                                qnnz_block ? q_value.data() : nullptr ,
                                int_vars ? integrality.data() : nullptr );

 if( use_custom_names && ( status != kHighsStatusError ) ) {
  std::array< char , kHighsMaximumStringLength > buf = {};
  for( HighsInt j = 0 ; j < nblock ; ++j )
   if( Highs_getColName( highs , j , buf.data() ) != kHighsStatusError )
    Highs_passColName( copy , j , buf.data() );
  for( HighsInt i = 0 ; i < nrow ; ++i )
   if( Highs_getRowName( highs , i , buf.data() ) != kHighsStatusError )
    Highs_passRowName( copy , i , buf.data() );
  }

 if( status != kHighsStatusError )
  Highs_writeModel( copy , name.c_str() );

 Highs_destroy( copy );

 if( status == kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::write_model: "
                             "Highs_passModel() failed" ) );

 }  // end( HiGHSMILPSolver::write_model )

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::guts_of_compute( void )
{
 // Note: locking, process_modifications() and the LP cut separation loop
 // (when intRelaxIntVars == 2) are all handled by MILPSolver::compute().
 // This method is only responsible for the actual HiGHS call.

 f_cert_answer = 0;  // the results are those of HiGHS

 // the changes to the Hessian made by the Modification are passed in one go
 pass_hessian( "guts_of_compute" );

 // HiGHS doesn't actually support MIQP problem
 if( ( int_vars > 0 ) && ( q_hessian_nnz > 0 ) )
  if( relax_int_vars == 0 ) // we are not relaxing int variables
    throw( std::runtime_error(
               "HiGHSMILPSolver::guts_of_compute: "
               "HiGHS cannot solve QP models where some of the variables "
               "must take integer values" ) );

 // if required, write the problem to file- - - - - - - - - - - - - - - - - -
 if( ! output_file.empty() ) {
  std::string output_file_lp;
  std::stringstream X(output_file);
  std::getline( X , output_file_lp , '.');
  output_file_lp = output_file_lp.append(".lp");
  write_model( output_file_lp );
 }

 // the actual call to HiGHS- - - - - - - - - - - - - - - - - - - - - - - - -

 // a MIP starts from scratch, but for the MIP start given to it: HiGHS
 // (1.16.0 at least) may answer a MIP solved again after the model has
 // changed with the solution of the previous run, feasible but no longer
 // optimal, and an objective value that is not even its own
 //
 // the last solution found is its MIP start, unless one is given: HiGHS
 // computes its row values on the model as it is now, and drops it if it
 // is no longer feasible [see f_incumbent]
 if( ( int_vars > 0 ) && ( relax_int_vars != 2 ) && ( ! f_mip_start ) ) {
  Highs_clearSolver( highs );
  if( ( ! f_incumbent.empty() ) &&
      ( HighsInt( f_incumbent.size() ) == Highs_getNumCol( highs ) ) )
   Highs_setSolution( highs , f_incumbent.data() , nullptr , nullptr ,
                      nullptr );
  }
 f_mip_start = false;

 // dispatch LP vs MIP: the MIP path is taken only if the model has integer
 // columns, i.e., with intRelaxIntVars == 0; with 1 or 2 the integer
 // Variable are loaded as continuous ones, int_vars is 0, and the LP (or
 // QP) path is taken, where no callback is installed; with 2 it is
 // MILPSolver::compute() that runs the cut separation loop around this
 // method
 if( ( int_vars > 0 ) && ( relax_int_vars != 2 ) ) {  // the MIP case- - - - -
  if( ( CutSepPar & 7 ) || follows_progress() ||
      ( UpCutOff < Inf< double >() ) || ( LwCutOff > - Inf< double >() ) ) {
   // the callback has to be set
   Highs_setCallback( highs,  & HiGHSMILPSolver_callback, this );

   // the interrupt checks the cutoffs, and is the only one always needed
   Highs_startCallback( highs , kHighsCallbackMipInterrupt );
   f_callback_set = true;

   if( CutSepPar & 3 ) // we do user cut separation
    throw( std::runtime_error(
               "HiGHSMILPSolver::guts_of_compute: "
               "HiGHS still doesn't support user cut separation" ) );

   if( CutSepPar & 4 )  // we do lazy constraint separation
    Highs_startCallback( highs , kHighsCallbackMipImprovingSolution );
   else  // which a previous solve may have asked for
    Highs_stopCallback( highs , kHighsCallbackMipImprovingSolution );
   }
  else
   if( f_callback_set ) {  // the callback was set, and is no longer needed
    Highs_setCallback( highs , nullptr , nullptr );
    f_callback_set = false;
    }
  }
 else
  // continuous case (LP): no MIP callback even if CutSepPar > 0; when
  // relax_int_vars == 2 the user-cut separation loop runs in
  // MILPSolver::compute() around this method
  if( f_callback_set ) {
   Highs_setCallback( highs , nullptr , nullptr );
   f_callback_set = false;
   }

 // the active set QP solver of HiGHS up to 1.15.1 may stall on a QP: it is
 // stopped after an iteration limit, unless the configuration sets one, and
 // the QP is solved again below [see QPWorkaround]
 const bool qp_help = QPWorkaround && ( q_hessian_nnz > 0 ) &&
                      ( int_vars == 0 );
 HighsInt qp_iter = 0;
 bool qp_iter_set = false;
 if( qp_help ) {
  Highs_getIntOptionValue( highs , "qp_iteration_limit" , & qp_iter );
  HighsInt dflt = 0;
  Highs_getIntOptionValues( highs , "qp_iteration_limit" , nullptr , nullptr ,
                            nullptr , & dflt );
  if( qp_iter == dflt ) {
   const auto size = Highs_getNumCol( highs ) + Highs_getNumRow( highs );
   Highs_setIntOptionValue( highs , "qp_iteration_limit" ,
                            std::max( HighsInt( QPIterationLimit ) ,
                                      HighsInt( QPIterationFactor * size ) ) );
   qp_iter_set = true;
   }
  }

 // an LP changed since its last run, which leaves HiGHS with no model
 // status, goes to the interior point passed whole [see pass_model_again()]
 if( ipm_on_lp() && ( ! f_passed_whole ) &&
     ( Highs_getModelStatus( highs ) == kHighsModelStatusNotset ) )
  pass_model_again();
 f_passed_whole = false;

 // the interior point of HiGHS is not given rows with no finite side,
 // neither on an LP nor on a QP, which HiPO builds the same way [see
 // bind_free_rows()]
 if( ipx_misplaces_free_rows && ipm_on_continuous() )
  bind_free_rows();

 restore_basis();

 f_lp_cutoff_stop = false;
 f_roundoff_optimum = false;
 const bool lp_cutoff = set_lp_cutoff();

 // the simplex of an LP stops at the smaller of its iteration limit and
 // intIPMFallback, and only if it is the latter the interior point takes
 // over [see below]
 HighsInt simplex_limit = 0;
 bool ipm_fallback_set = false;
 if( ( ipm_fallback > 0 ) && ( int_vars == 0 ) && ( q_hessian_nnz == 0 ) &&
     ( ! ipm_on_lp() ) ) {
  Highs_getIntOptionValue( highs , "simplex_iteration_limit" ,
                           & simplex_limit );
  if( ipm_fallback < simplex_limit ) {
   Highs_setIntOptionValue( highs , "simplex_iteration_limit" ,
                            ipm_fallback );
   ipm_fallback_set = true;
   }
  }

 // Call HiGHS to solve the problem; a QP that fails is dealt with below
 if( ( run_highs() == -1 ) && ( ! qp_help ) ) {
  // An error happened during the call of HiGHS_run. Notice that this is not
  // an error related to the model and so the model status could be incorrect.
  std::cerr
   << "WARNING: An unmanaged error occurred during the execution of  "
   << "HiGHS_run" << std::endl;
 }

 // a run that ends in error may leave no model status at all, which says
 // nothing of the model, and is handled as Unknown [see below]
 const auto not_solved = []( int status ) {
  return( ( status == kHighsModelStatusUnknown ) ||
          ( status == kHighsModelStatusNotset ) );
  };

 if( ipm_fallback_set )
  Highs_setIntOptionValue( highs , "simplex_iteration_limit" ,
                           simplex_limit );

 int m_status;
 m_status = Highs_getModelStatus( highs );

 // an LP that HiGHS calls optimal with a solution that is not primal
 // feasible has not been solved: on a badly scaled LP the simplex can end
 // with primal infeasibilities above the tolerance that its clean-up does
 // not remove, and the status Unknown becomes Optimal all the same, while
 // there is no solution for has_var_solution() to report; it is solved
 // again as an LP whose status is Unknown is
 const auto infeasible_optimum = [ & ]( int status ) {
  if( ( status != kHighsModelStatusOptimal ) || ( int_vars > 0 ) ||
      ( q_hessian_nnz > 0 ) || f_roundoff_optimum )
   return( false );
  HighsInt sol_status = kHighsSolutionStatusNone;
  Highs_getIntInfoValue( highs , "primal_solution_status" , & sol_status );
  return( sol_status != kHighsSolutionStatusFeasible );
  };

 // If an LP is solved and then modified, the original optimal basis is used
 // to provide a starting basis for the modified LP.
 // Sometimes, HiGHS could produce an error when solving from the advanced
 // basis, returning a model status Unknown, or no model status at all when
 // the run itself ends in error (the dual simplex of HiGHS 1.15.1 does so
 // on a badly scaled LP warm-started from the basis of the previous one,
 // which it solves from scratch). In such cases, we can try to re-solve the
 // model from scratch.
 if( not_solved( m_status ) || infeasible_optimum( m_status ) ) {
  Highs_clearSolver( highs );

  // Call HiGHS to solve the problem
  if( run_highs() == -1 ) {
   // An error happened during the call of HiGHS_run. Notice that this is not
   // an error related to the model and so the model status could be incorrect.
   std::cerr
    << "WARNING: An unmanaged error occurred during the execution of  "
    << "HiGHS_run" << std::endl;
   }

  m_status = Highs_getModelStatus( highs );
  }

 // an LP found unbounded is solved again from scratch, without the
 // presolve: on a badly scaled LP the dual simplex of HiGHS (1.16.0 at
 // least) can stop at a basis that is not dual feasible, starting from the
 // basis of the previous solve or from the presolved LP, and call the LP
 // unbounded, which the solve from scratch of the LP as it is either
 // confirms or corrects; so is one that the presolve calls unbounded or
 // infeasible, which the simplex tells apart
 if( ( ( m_status == kHighsModelStatusUnbounded ) ||
       ( m_status == kHighsModelStatusUnboundedOrInfeasible ) ) &&
     ( int_vars == 0 ) && ( q_hessian_nnz == 0 ) ) {
  std::array< char , kHighsMaximumStringLength > presolve = {};
  Highs_getStringOptionValue( highs , "presolve" , presolve.data() );
  Highs_setStringOptionValue( highs , "presolve" , "off" );
  Highs_clearSolver( highs );

  if( run_highs() == -1 )
   std::cerr << "WARNING: An unmanaged error occurred during the execution "
                "of HiGHS_run from scratch" << std::endl;

  Highs_setStringOptionValue( highs , "presolve" , presolve.data() );
  m_status = Highs_getModelStatus( highs );
  }

 // a continuous problem is unbounded if it has a feasible point and a
 // direction of recession along which the objective decreases, checked on
 // the model [see descent_ray()], which is looked for only when HiGHS has
 // not proved the problem bounded, and once: it is the problem that is
 // unbounded, not a solve of it
 int unbounded = -1;  // -1 = not checked yet
 int feasible = -2;   // -2 = not checked yet [see feasible_point()]
 HiGHSModel model;
 bool has_model = false;
 const auto read_model = [ & ]( void ) {
  if( ! has_model )
   has_model = get_model( highs , model );
  return( has_model );
  };
 const auto is_feasible = [ & ]( void ) {
  if( feasible == -2 )
   feasible = read_model() ? timed( ePhaseSolve , [ & ] {
    return( feasible_point( model ) ); } ) : -1;
  return( feasible );
  };
 const auto is_unbounded = [ & ]( void ) {
  if( unbounded < 0 )
   unbounded = ( int_vars == 0 ) && read_model() &&
    timed( ePhaseSolve , [ & ] { return( descent_ray( model ) ); } ) &&
               ( is_feasible() > 0 );
  return( unbounded > 0 );
  };

 // a QP the active set has not solved, nor found infeasible or unbounded,
 // is solved again from scratch, which gets it out of a stall, and then,
 // if still not solved, with the larger regularizations of the Hessian
 // QPRegularization and QPRetryRegularization (after the default of
 // HiGHS, if the configuration sets a smaller one), all of them scaled
 // to the Hessian [see the class], after which the
 // regularization goes back to what it was; a QP that none of these
 // solves, and that is not unbounded, stops the Solver, rather than
 // leaving whoever called it with a solution that is not there [see
 // QPWorkaround]
 //
 // the answer unbounded is taken only if checked: the active set (up to
 // 1.15.1 at least) gives it for some convex QP, which it takes for a
 // nonconvex one, even with all its columns bounded
 //
 // and the answer optimal only if its value and its primal-dual objective
 // error are numbers: the active set (up to 1.15.1 at least) goes through
 // iterates whose value is NaN on some masters of a bundle method, and
 // still calls optimal the point where it ends, which is not the optimum
 const auto nan_optimum = [ & ]( void ) {
  double value = 0;
  double pd_error = 0;
  Highs_getDoubleInfoValue( highs , "objective_function_value" , & value );
  return( ( ! std::isfinite( value ) ) ||
          ( ( Highs_getDoubleInfoValue( highs ,
					"primal_dual_objective_error" ,
					& pd_error ) == kHighsStatusOk ) &&
            std::isnan( pd_error ) ) );
  };
 const auto definite = [ & ]( int status ) {
  return( ( ( status == kHighsModelStatusOptimal ) && ( ! nan_optimum() ) ) ||
          ( status == kHighsModelStatusInfeasible ) ||
          ( ( ( status == kHighsModelStatusUnbounded ) ||
              ( status == kHighsModelStatusUnboundedOrInfeasible ) ) &&
            is_unbounded() ) ||
          ( status == kHighsModelStatusTimeLimit ) );
  };
 //
 // the attempt after the one from scratch is made with the other kind of
 // QP solver of HiGHS: the interior point ("solver" = "ipm"), which HiGHS
 // (from 1.16 on) has for QPs and which solves some that the active set
 // ends with a solution that is not optimal, if the configuration asks for
 // the active set (or lets HiGHS choose), and the active set ("qpasm")
 // if it asks for an interior point ("ipm" or "hipo"), whose status on
 // some masters of a bundle with a level is neither optimal nor any other
 // answer; the last one has the regularization of the configuration
 // and the primal feasibility tolerance QPFeasTol: the active set (up to
 // 1.15.1 at least) ends some QPs at a point that violates a row by more
 // than the tolerance, which HiGHS calls a solve error; its solution is
 // checked by compute() with QPFeasTol [see QPFeasTol]
 if( qp_help && ( ! definite( m_status ) ) ) {
  double reg = 0;
  double ptol = 0;
  std::array< char , kHighsMaximumStringLength > solver_option = {};
  Highs_getDoubleOptionValue( highs , "qp_regularization_value" , & reg );
  Highs_getDoubleOptionValue( highs , "primal_feasibility_tolerance" ,
			      & ptol );
  Highs_getStringOptionValue( highs , "solver" , solver_option.data() );
  const std::string asked = solver_option.data();
  const char * other = ( ( asked == "ipm" ) || ( asked == "hipo" ) ) ?
                       "qpasm" : "ipm";
  // the regularizations are absolute, and they are scaled by the
  // smallest nonzero diagonal entry of the Hessian in absolute value
  // (negative in a concave maximization), if below 1, so that they do
  // not turn a QP whose Hessian is tiny into another one
  double scale = 1;
  for( std::size_t j = 0 ; j < q_hessian.size() ; ++j )
   if( ( ! q_hessian[ j ].empty() ) &&
       ( q_hessian[ j ].front().first == int( j ) ) &&
       ( q_hessian[ j ].front().second != 0 ) )
    scale = std::min( scale , std::abs( q_hessian[ j ].front().second ) );
  double dflt = 0;
  Highs_getDoubleOptionValues( highs , "qp_regularization_value" , nullptr ,
                               nullptr , nullptr , & dflt );
  struct attempt { double r , pt; const char * solver; };
  std::vector< attempt > attempts = { { reg , ptol , solver_option.data() } ,
				      { reg , ptol , other } };
  for( double r : { dflt , QPRegularization , QPRetryRegularization } )
   if( scale * r > attempts.back().r )
    attempts.push_back( { scale * r , ptol , solver_option.data() } );
  if( QPFeasTol > ptol )
   attempts.push_back( { reg , QPFeasTol , solver_option.data() } );
  for( const auto & [ r , pt , solver ] : attempts ) {
   Highs_clearSolver( highs );
   Highs_setDoubleOptionValue( highs , "qp_regularization_value" , r );
   Highs_setDoubleOptionValue( highs , "primal_feasibility_tolerance" ,
			       pt );
   Highs_setStringOptionValue( highs , "solver" , solver );
   run_highs();
   m_status = Highs_getModelStatus( highs );
   if( definite( m_status ) ) {
    if( ( pt > ptol ) && ( m_status == kHighsModelStatusOptimal ) )
     check_tol = std::max( check_tol , pt );
    break;
    }
   }
  Highs_setDoubleOptionValue( highs , "qp_regularization_value" , reg );
  Highs_setDoubleOptionValue( highs , "primal_feasibility_tolerance" ,
			      ptol );
  Highs_setStringOptionValue( highs , "solver" , solver_option.data() );
  }

 if( qp_iter_set )
  Highs_setIntOptionValue( highs , "qp_iteration_limit" , qp_iter );

 // an optimal QP whose primal and dual values do not agree may not have
 // been solved, e.g., an unbounded one that the active set has stopped at a
 // finite point, which is then unbounded if checked, or have been solved
 // with a wrong dual value: compute() checks the optimality conditions of
 // the solution [see QPWorkaround]
 if( qp_help && ( m_status == kHighsModelStatusOptimal ) ) {
  double pd_error = 0;
  if( ( Highs_getDoubleInfoValue( highs , "primal_dual_objective_error" ,
				  & pd_error ) == kHighsStatusOk ) &&
      ( ! ( pd_error <= QPObjectiveError ) ) ) {
   if( is_unbounded() )
    m_status = kHighsModelStatusUnbounded;
   else
    check_tol = std::max( check_tol , QPCheckTol );
   }
  }

 if( qp_help && ( ! definite( m_status ) ) && is_unbounded() )
  m_status = kHighsModelStatusUnbounded;

 // a continuous problem still unbounded or infeasible is infeasible if it
 // has no feasible point, unbounded if checked to be, and not solved
 // otherwise
 if( ( m_status == kHighsModelStatusUnboundedOrInfeasible ) &&
     ( int_vars == 0 ) ) {
  if( is_feasible() == 0 )
   m_status = kHighsModelStatusInfeasible;
  else
   m_status = is_unbounded() ? kHighsModelStatusUnbounded
                             : kHighsModelStatusUnknown;
  }

 // a QP that none of the attempts has solved ends with kError, the log
 // saying which Solver or stabilization to use instead: the caller decides
 // what to do with it
 if( qp_help && ( ! definite( m_status ) ) ) {
  if( f_log && ( log_verbosity >= 1 ) ) {
   std::array< char , kHighsMaximumStringLength > solver_option = {};
   Highs_getStringOptionValue( highs , "solver" , solver_option.data() );
   const std::string asked = solver_option.data();
   const bool interior = ( asked == "ipm" ) || ( asked == "hipo" );
   *f_log << "HiGHSMILPSolver::guts_of_compute: the QP solvers of HiGHS ("
	  << asked << ( interior ? " and the active set"
		                 : " and the interior point" )
	  << ") have not solved a convex QP, neither from scratch nor with a"
	     " larger regularization of the Hessian or feasibility tolerance;"
	     " solve it with another Solver (e.g., GRBMILPSolver or"
	     " CPXMILPSolver), or, if it is the master problem of a bundle,"
	     " use a stabilization whose master is a linear program (the"
	     " trust region, intMPStbl 4)" << std::endl;
   }
  m_status = kHighsModelStatusSolveError;
  }

 // An LP that is neither solved nor proved anything is solved once more
 // with the other algorithm, the simplex if an interior point was asked for
 // and the interior point otherwise: the dual simplex can still return
 // Unknown after a restart from scratch, and the interior point of HiGHS
 // (up to 1.15.1 at least) fails at random with a solve error on an LP with
 // a free row that is not the last one, reading past the end of its list of
 // free rows (ERGO-Code/HiGHS#3319), which it is no longer given [see
 // bind_free_rows()]. LP-only, since "solver = ipm" is not valid for MIP
 // models. The same is done with an LP whose simplex intIPMFallback has
 // stopped, which goes to the interior point
 if( ( not_solved( m_status ) ||
       ( m_status == kHighsModelStatusSolveError ) ||
       infeasible_optimum( m_status ) ||
       ( ipm_fallback_set &&
         ( m_status == kHighsModelStatusIterationLimit ) ) ) &&
     ( int_vars == 0 ) && ( q_hessian_nnz == 0 ) ) {
  std::array< char , kHighsMaximumStringLength > solver_option = {};
  Highs_getStringOptionValue( highs , "solver" , solver_option.data() );
  const std::string solver( solver_option.data() );
  const bool ipm = ( solver == "ipm" ) || ( solver == "ipx" ) ||
                   ( solver == "hipo" );

  Highs_clearSolver( highs );
  if( ipx_misplaces_free_rows && ( ! ipm ) )
   bind_free_rows();
  Highs_setStringOptionValue( highs , "solver" , ipm ? "simplex" : "ipm" );

  if( run_highs() == kHighsStatusError )
   std::cerr << "WARNING: An unmanaged error occurred during the execution "
                "of HiGHS_run with the " << ( ipm ? "simplex" : "IPM" )
             << " fallback" << std::endl;

  m_status = Highs_getModelStatus( highs );
  Highs_setStringOptionValue( highs , "solver" , solver_option.data() );
  }

 // an LP Unknown, or optimal with no primal feasible solution, whose dual
 // solution is feasible and whose primal one violates no row nor bound by
 // more than the rounding of its magnitude is solved: the absolute
 // tolerance of HiGHS is below the rounding of rows with large sides [see
 // RoundoffTol]
 const auto roundoff_optimum = [ & ]( void ) {
  if( ( ( m_status != kHighsModelStatusUnknown ) &&
        ( ! infeasible_optimum( m_status ) ) ) || ( int_vars > 0 ) ||
      ( q_hessian_nnz > 0 ) )
   return( false );
  HighsInt dss = kHighsSolutionStatusNone;
  Highs_getIntInfoValue( highs , "dual_solution_status" , & dss );
  if( dss != kHighsSolutionStatusFeasible )
   return( false );
  double ptol = 0;
  Highs_getDoubleOptionValue( highs , "primal_feasibility_tolerance" ,
                              & ptol );
  const double inf = Highs_getInfinity( highs );
  const auto within = [ & ]( double v , double l , double u ) {
   double mag = std::abs( v );
   if( l > - inf ) mag = std::max( mag , std::abs( l ) );
   if( u < inf ) mag = std::max( mag , std::abs( u ) );
   const double tol = ptol + RoundoffTol * mag;
   return( ( v >= l - tol ) && ( v <= u + tol ) );
   };

  const HighsInt nc = Highs_getNumCol( highs );
  const HighsInt nr = Highs_getNumRow( highs );
  std::vector< double > col_value( nc ) , col_dual( nc );
  std::vector< double > row_value( nr ) , row_dual( nr );
  std::vector< double > lower( std::max( nc , nr ) );
  std::vector< double > upper( lower.size() );
  HighsInt num , nz;
  if( Highs_getSolution( highs , col_value.data() , col_dual.data() ,
                         row_value.data() , row_dual.data() )
      == kHighsStatusError )
   return( false );
  if( nc ) {
   Highs_getColsByRange( highs , 0 , nc - 1 , & num , nullptr ,
                         lower.data() , upper.data() , & nz , nullptr ,
                         nullptr , nullptr );
   for( HighsInt j = 0 ; j < nc ; ++j )
    if( ! within( col_value[ j ] , lower[ j ] , upper[ j ] ) )
     return( false );
   }
  if( nr ) {
   Highs_getRowsByRange( highs , 0 , nr - 1 , & num , lower.data() ,
                         upper.data() , & nz , nullptr , nullptr ,
                         nullptr );
   for( HighsInt i = 0 ; i < nr ; ++i )
    if( ! within( row_value[ i ] , lower[ i ] , upper[ i ] ) )
     return( false );
   }
  f_roundoff_optimum = true;
  m_status = kHighsModelStatusOptimal;
  return( true );
  };

 // an LP that none of the above has solved nor proved anything about, not
 // even up to rounding, is given a last chance with the primal simplex from
 // scratch, without the presolve: on a badly scaled infeasible LP the dual
 // simplex can end Unknown, from the previous basis and from scratch alike,
 // the interior point gives no certificate of infeasibility, and it is the
 // phase 1 of the primal simplex that proves it; the solution of the
 // interior point that is optimal up to rounding is kept, since the primal
 // simplex from scratch can call such a badly scaled LP unbounded
 if( ( not_solved( m_status ) ||
       ( m_status == kHighsModelStatusSolveError ) ||
       infeasible_optimum( m_status ) ) &&
     ( int_vars == 0 ) && ( q_hessian_nnz == 0 ) && ( ! roundoff_optimum() ) )
  m_status = run_primal_simplex();

 roundoff_optimum();

 if( lp_cutoff )
  reset_lp_cutoff();

 // the dual simplex stopped by the bound on its objective that
 // set_lp_cutoff() gives it has stopped at the cutoff of this Solver
 if( lp_cutoff && ( m_status == kHighsModelStatusObjectiveBound ) ) {
  f_lp_cutoff_stop = true;
  sol_status = kCutOff;
  }
 else
  // an LP still optimal with no primal feasible solution has none to give,
  // and no bound, but its dual solution may still serve (say, for a cut)
  if( infeasible_optimum( m_status ) )
   sol_status = kLowPrecision;
  else
   sol_status = decode_model_status( m_status );

 if( certify_basis > 0 )
  keep_basis( m_status );
 else
  f_cert.ready = false;

 // the solution of a MIP is the start of the next one [see f_incumbent]
 if( ( int_vars > 0 ) && ( relax_int_vars != 2 ) ) {
  HighsInt pss = kHighsSolutionStatusNone;
  Highs_getIntInfoValue( highs , "primal_solution_status" , & pss );
  if( pss == kHighsSolutionStatusFeasible ) {
   f_incumbent.resize( Highs_getNumCol( highs ) );
   Highs_getSolution( highs , f_incumbent.data() , nullptr , nullptr ,
                      nullptr );
   }
  }

 return( sol_status );

 }  // end( HiGHSMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::set_lp_cutoff( void )
{
 // the cutoff on the lower bound that the dual simplex certifies in a
 // minimization [see dblUpCutOff in Solver.h]; HiGHS lacks the constant of
 // the objective
 if( ( ( int_vars > 0 ) && ( relax_int_vars == 0 ) ) || q_hessian_nnz ||
     numquadrows )
  return( false );
 // HiGHS acts on objective_bound only when minimizing
 HighsInt sense;
 Highs_getObjectiveSense( highs , & sense );
 if( sense != kHighsObjSenseMinimize )
  return( false );
 const double cut = UpCutOff;
 if( ! std::isfinite( cut ) )
  return( false );

 std::array< char , kHighsMaximumStringLength > solver = {};
 Highs_getStringOptionValue( highs , "solver" , solver.data() );
 f_saved_solver = solver.data();
 Highs_getDoubleOptionValue( highs , "objective_bound" , & f_saved_cutoff );
 Highs_getIntOptionValue( highs , "simplex_strategy" , & f_saved_strategy );
 std::array< char , kHighsMaximumStringLength > presolve = {};
 Highs_getStringOptionValue( highs , "presolve" , presolve.data() );
 f_saved_presolve = presolve.data();
 Highs_setDoubleOptionValue( highs , "objective_bound" ,
                             cut - constant_value );
 Highs_setStringOptionValue( highs , "solver" , "simplex" );
 Highs_setIntOptionValue( highs , "simplex_strategy" , 1 );  // dual simplex
 // the bound is not acted upon in the solve of a presolved model, which
 // runs to the optimum
 Highs_setStringOptionValue( highs , "presolve" , "off" );
 return( true );

 }  // end( HiGHSMILPSolver::set_lp_cutoff )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::reset_lp_cutoff( void )
{
 Highs_setDoubleOptionValue( highs , "objective_bound" , f_saved_cutoff );
 Highs_setStringOptionValue( highs , "solver" , f_saved_solver.c_str() );
 Highs_setIntOptionValue( highs , "simplex_strategy" , f_saved_strategy );
 Highs_setStringOptionValue( highs , "presolve" , f_saved_presolve.c_str() );

 }  // end( HiGHSMILPSolver::reset_lp_cutoff )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::set_objective_limit( double limit )
{
 // objective_bound, which HiGHS acts upon only when minimizing, and which
 // lacks the constant of the objective
 HighsInt sense;
 Highs_getObjectiveSense( highs , & sense );
 if( sense != kHighsObjSenseMinimize )
  return( false );
 Highs_getDoubleOptionValue( highs , "objective_bound" , & f_saved_est_limit );
 const double lim = limit - constant_value;
 if( lim >= f_saved_est_limit )
  return( false );
 Highs_setDoubleOptionValue( highs , "objective_bound" , lim );
 return( true );

 }  // end( HiGHSMILPSolver::set_objective_limit )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::reset_objective_limit( void )
{
 Highs_setDoubleOptionValue( highs , "objective_bound" , f_saved_est_limit );

 }  // end( HiGHSMILPSolver::reset_objective_limit )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::keep_basis( int m_status )
{
 f_cert.ready = false;
 if( ( sol_status != kOK ) || ( m_status != kHighsModelStatusOptimal ) ||
     f_roundoff_optimum || ( ( int_vars > 0 ) && ( relax_int_vars == 0 ) ) ||
     ( q_hessian_nnz > 0 ) || ( numquadrows > 0 ) || free_rows_bound() ||
     ipm_on_lp() )
  return;

 HighsInt pss = kHighsSolutionStatusNone;
 HighsInt dss = kHighsSolutionStatusNone;
 HighsInt validity = kHighsBasisValidityInvalid;
 Highs_getIntInfoValue( highs , "primal_solution_status" , & pss );
 Highs_getIntInfoValue( highs , "dual_solution_status" , & dss );
 Highs_getIntInfoValue( highs , "basis_validity" , & validity );
 if( ( pss != kHighsSolutionStatusFeasible ) ||
     ( dss != kHighsSolutionStatusFeasible ) ||
     ( validity != kHighsBasisValidityValid ) )
  return;

 const HighsInt nc = Highs_getNumCol( highs );
 const HighsInt nr = Highs_getNumRow( highs );
 auto & c = f_cert;
 c.col_value.resize( nc );
 c.col_dual.resize( nc );
 c.col_lower.resize( nc );
 c.col_upper.resize( nc );
 c.col_cost.resize( nc );
 c.col_status.resize( nc );
 c.row_value.resize( nr );
 c.row_dual.resize( nr );
 c.row_lower.resize( nr );
 c.row_upper.resize( nr );
 c.row_status.resize( nr );
 c.basic.resize( nr );

 HighsInt num , nz;
 if( nc )
  Highs_getColsByRange( highs , 0 , nc - 1 , & num , c.col_cost.data() ,
                        c.col_lower.data() , c.col_upper.data() , & nz ,
                        nullptr , nullptr , nullptr );
 if( nr )
  Highs_getRowsByRange( highs , 0 , nr - 1 , & num , c.row_lower.data() ,
                        c.row_upper.data() , & nz , nullptr , nullptr ,
                        nullptr );

 // the basic variables come with a factorization of the basis, which HiGHS
 // makes here if its last solve has not left one
 std::vector< HighsInt > cst( nc ) , rst( nr ) , basic( nr );
 if( ( Highs_getSolution( highs , c.col_value.data() , c.col_dual.data() ,
                          c.row_value.data() , c.row_dual.data() )
       != kHighsStatusOk ) ||
     ( Highs_getBasis( highs , cst.data() , rst.data() )
       != kHighsStatusOk ) ||
     ( nr && ( Highs_getBasicVariables( highs , basic.data() )
               != kHighsStatusOk ) ) )
  return;

 auto status = []( HighsInt st ) {
  switch( st ) {
   case( kHighsBasisStatusBasic ): return( BasisCert::kBasic );
   case( kHighsBasisStatusLower ): return( BasisCert::kAtLower );
   case( kHighsBasisStatusUpper ): return( BasisCert::kAtUpper );
   case( kHighsBasisStatusZero ):  return( BasisCert::kFree );
   default:                        return( BasisCert::kOther );
   }
  };
 std::transform( cst.begin() , cst.end() , c.col_status.begin() , status );
 std::transform( rst.begin() , rst.end() , c.row_status.begin() , status );
 std::copy( basic.begin() , basic.end() , c.basic.begin() );

 // the factorization HiGHS has is that of this basis
 for( auto var : c.basic )
  if( ( var >= 0 ? c.col_status[ var ] : c.row_status[ - var - 1 ] ) !=
      BasisCert::kBasic )
   return;

 c.obj = Highs_getObjectiveValue( highs );
 c.ready = true;

 }  // end( HiGHSMILPSolver::keep_basis )

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::certify_bounds( void )
{
 f_cert_answer = 0;
 auto & c = f_cert;
 if( ! c.ready )
  return( kUnEval );

 const HighsInt nc = Highs_getNumCol( highs );
 const HighsInt nr = Highs_getNumRow( highs );
 if( ( HighsInt( c.col_value.size() ) != nc ) ||
     ( HighsInt( c.row_value.size() ) != nr ) || free_rows_bound() ||
     ( q_hessian_nnz > 0 ) || ( numquadrows > 0 ) ||
     ( ( int_vars > 0 ) && ( relax_int_vars == 0 ) ) || ipm_on_lp() ) {
  c.ready = false;  // not the problem whose basis is kept
  return( kUnEval );
  }

 // the bounds now
 std::vector< double > cl( nc ) , cu( nc ) , rl( nr ) , ru( nr );
 HighsInt num , nz;
 if( nc )
  Highs_getColsByRange( highs , 0 , nc - 1 , & num , nullptr , cl.data() ,
                        cu.data() , & nz , nullptr , nullptr , nullptr );
 if( nr )
  Highs_getRowsByRange( highs , 0 , nr - 1 , & num , rl.data() , ru.data() ,
                        & nz , nullptr , nullptr , nullptr );

 double ptol = 0;
 double dtol = 0;
 Highs_getDoubleOptionValue( highs , "primal_feasibility_tolerance" , & ptol );
 Highs_getDoubleOptionValue( highs , "dual_feasibility_tolerance" , & dtol );
 HighsInt sense = kHighsObjSenseMinimize;
 Highs_getObjectiveSense( highs , & sense );
 const double sgn = ( sense == kHighsObjSenseMinimize ) ? 1 : -1;

 // the columns of the nonbasic variables that move
 auto column = [ & ]( const std::vector< int > & cols ,
                      const std::vector< double > & move ,
                      std::vector< double > & rhs ) {
  const HighsInt k = cols.size();
  std::vector< HighsInt > set( cols.begin() , cols.end() ) , start( k );
  HighsInt kn , knz;
  if( Highs_getColsBySet( highs , k , set.data() , & kn , nullptr ,
                          nullptr , nullptr , & knz , start.data() , nullptr ,
                          nullptr ) != kHighsStatusOk )
   return( false );
  std::vector< HighsInt > index( knz );
  std::vector< double > value( knz );
  if( Highs_getColsBySet( highs , k , set.data() , & kn , nullptr ,
                          nullptr , nullptr , & knz , start.data() ,
                          index.data() , value.data() ) != kHighsStatusOk )
   return( false );
  for( HighsInt h = 0 ; h < k ; ++h ) {
   const HighsInt end = ( h + 1 < k ) ? start[ h + 1 ] : knz;
   for( HighsInt e = start[ h ] ; e < end ; ++e )
    rhs[ index[ e ] ] -= value[ e ] * move[ h ];
   }
  return( true );
  };

 // one solve with the factorization of HiGHS, whose logical of row i is
 // - ( A x )_i; the indices of the nonzeros of the solution are not asked
 // for: HiGHS (1.16.1 at least) writes them wrongly when the solve has not
 // tracked them
 auto solve = [ & ]( std::vector< double > & rhs ,
                     std::vector< double > & w ) {
  HighsInt wnz = 0;
  return( Highs_getBasisSolve( highs , rhs.data() , w.data() , & wnz ,
                               nullptr ) == kHighsStatusOk );
  };

 double value = 0;
 const int res = move_basis( cl , cu , rl , ru , sgn ,
                             Highs_getInfinity( highs ) , ptol , dtol ,
                             column , solve , value );
 if( res < 0 ) {
  c.ready = false;  // no factorization at hand
  return( kUnEval );
  }

 f_lp_cutoff_stop = false;
 f_roundoff_optimum = false;

 if( res == 1 ) {  // still optimal: the new solution is the one kept
  f_cert_answer = 1;
  return( sol_status = kOK );
  }

 // the value of the basic solution is the one of the dual solution of the
 // basis, a bound that may reach the cutoff
 const double bound = value + constant_value;
 if( ( res == 2 ) &&
     ( ( sgn > 0 ) ? ( bound >= UpCutOff ) : ( bound <= LwCutOff ) ) ) {
  f_cert_answer = 2;
  f_cert_bound = bound;
  return( sol_status = kCutOff );
  }

 return( kUnEval );

 }  // end( HiGHSMILPSolver::certify_bounds )

/*--------------------------------------------------------------------------*/

Solver::OFValue HiGHSMILPSolver::certified_value( bool lower ) const
{
 if( f_cert_answer == 1 )
  return( f_cert.obj + constant_value );

 HighsInt sense = kHighsObjSenseMinimize;
 Highs_getObjectiveSense( highs , & sense );
 const bool min = ( sense == kHighsObjSenseMinimize );
 if( lower )
  return( min ? f_cert_bound : - Inf< OFValue >() );
 return( min ? Inf< OFValue >() : f_cert_bound );

 }  // end( HiGHSMILPSolver::certified_value )

/*--------------------------------------------------------------------------*/


int HiGHSMILPSolver::decode_model_status( int status )
{
 DEBUG_LOG( "HiGHS_ModelStatus returned " << status << std::endl );

 /* The following are the symbols that may represent the status of
 * a HiGHS solution as returned by Highs_getModelStatus
 * as listed in the Enum section on HiGHS Documentation. */

 switch(status) {
  case( kHighsModelStatusNotset ):
   // The model status has not been set.
  case( kHighsModelStatusLoadError ):
   // There has been an error in the load of the model.
  case( kHighsModelStatusModelError ):
   // There is an error in the model.
  case( kHighsModelStatusPresolveError ):
   // There has been an error in the presolve phase.
  case( kHighsModelStatusSolveError ):
   // There has been an error when solving the model.
  case( kHighsModelStatusPostsolveError ):
   // There has been an error in the postsolve phase.
   return( kError );
  case( kHighsModelStatusInterrupt ):
   // The run was interrupted, by the callback when a cutoff is reached
   // [see callback()]: nothing is proved, as for an aborted run of the
   // other :MILPSolver.
   return( kError );
  case( kHighsModelStatusModelEmpty ):
   // The model is empty.
   return( kError );
  case( kHighsModelStatusOptimal ):
   // The model has been solved to optimality.
   return( kOK );
  case( kHighsModelStatusInfeasible ):
   // The model is infeasible.
   return( kInfeasible );
  case( kHighsModelStatusUnboundedOrInfeasible ):
   // The model is unbounded or infeasible.
  case( kHighsModelStatusUnbounded ):
   // The model is unbounded.
   return( kUnbounded );
  case( kHighsModelStatusObjectiveBound ):
   // The bound on the model objective value has been reached.
  case( kHighsModelStatusObjectiveTarget ):
   // The target value for the model objective has been reached.
   return( kOK );
  case( kHighsModelStatusTimeLimit ):
   // The run time limit has been reached.
   return( kStopTime );
  case( kHighsModelStatusIterationLimit ):
   // The iteration limit has been reached.
   return( kStopIter );
  case( kHighsModelStatusUnknown ):
   //  The model status is unknown.
   return( kError );
  case( kHighsModelStatusSolutionLimit ):
   // The MIP solver has reached the limit on the number of LPs solved.
   return( kOK );
  default:;
 }

 throw( std::runtime_error(
            "HiGHSMILPSolver::decode_model_status: "
            "HiGHS_ModelStatus returned unknown status " +
			    std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue HiGHSMILPSolver::stopped_dual_bound( OFValue none )
{
 // a continuous model stopped at the cutoff of the dual simplex [see
 // set_lp_cutoff()] is proven to have the optimum on the other side of it
 if( f_lp_cutoff_stop ) {
  HighsInt sense;
  Highs_getObjectiveSense( highs , & sense );
  return( ( sense == kHighsObjSenseMinimize ) ? UpCutOff : LwCutOff );
  }

 // the integer variables are integer for HiGHS only if they are not relaxed
 if( ( int_vars == 0 ) || ( relax_int_vars != 0 ) )
  return( none );

 double bound;
 if( Highs_getDoubleInfoValue( highs , "mip_dual_bound" , & bound ) !=
     kHighsStatusOk )
  return( none );
 return( bound + constant_value );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue HiGHSMILPSolver::get_lb( void )
{
 if( f_cert_answer )  // answered by the kept basis [see certify_bounds()]
  return( certified_value( true ) );

 OFValue lower_bound = 0;
 int sense;
 Highs_getObjectiveSense( highs , &sense );

 switch( sense ) {
  case( kHighsObjSenseMinimize ):  // Minimization problem - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): lower_bound = Inf< OFValue >();  break;
    case( kOK ):
    case( kUnEval ): // Sometimes it could be asked also during the computation
      lower_bound = Highs_getObjectiveValue( highs );
      lower_bound += constant_value;
      break;

    // if the algorithm has been stopped, the value of the solution it has is
    // not a lower bound: that of a MIP is the dual bound of the search, and
    // an LP stopped has none
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
      lower_bound = stopped_dual_bound( -Inf< OFValue >() );
      break;

    default:
     // If HiGHS does not state that an optimal solution has been found
     // then we do not have enough information to provide a "good" lower bound
     // (the problem may be unbounded and HiGHS has not detected it yet).
     // Therefore, in this case, the lower bound should be -Inf.
     lower_bound = -Inf< OFValue >();
    }
   break;

  case( kHighsObjSenseMaximize ):  // Maximization problem - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = Inf< OFValue >(); break;
    case( kInfeasible ): lower_bound = -Inf< OFValue >(); break;

    // if the algorithm has been stopped, the bound only exists if a
    // feasible solution has been generated
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
    case( kUnEval ): // Sometimes it could be asked also during the computation
     if( ! has_var_solution() ) {
      lower_bound = - Inf< OFValue >();
      break;
      }

    case( kOK ):
     lower_bound = Highs_getObjectiveValue( highs );
     lower_bound += constant_value;
     break;

    default:  // Same as above
     lower_bound = -Inf< OFValue >();
    }
   break;

  default:
   throw( std::runtime_error(
              "HiGHSMILPSolver::get_lb: Objective type not yet defined" ) );
  }

 return( safe_bound_or( lower_bound , true ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue HiGHSMILPSolver::get_ub( void )
{
 if( f_cert_answer )  // answered by the kept basis [see certify_bounds()]
  return( certified_value( false ) );

 OFValue upper_bound = 0;
 int sense;
 Highs_getObjectiveSense( highs , &sense );

 switch( sense ) {
  case( kHighsObjSenseMinimize ):  // Minimization problem - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): upper_bound = Inf< OFValue >(); break;

    // if the algorithm has been stopped, the bound only exists if a
    // feasible solution has been generated
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
    case( kUnEval ): // Sometimes it could be asked also during the computation
     if( ! has_var_solution() ) {
      upper_bound = Inf< OFValue >();
      break;
      }

    case( kOK ):
     upper_bound = Highs_getObjectiveValue( highs );
     upper_bound += constant_value;
     break;

    default:
     // If HiGHS does not state that an optimal solution has been found
     // then we do not have enough information to provide a "good" upper bound
     // (the problem may be unbounded and HiGHS has not detected it yet).
     // Therefore, in this case, the upper bound should be +Inf.
     upper_bound = Inf< OFValue >();
    }
   break;

  case( kHighsObjSenseMaximize ):  // Maximization problem - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = Inf< OFValue >(); break;
    case( kInfeasible ): upper_bound = -Inf< OFValue >(); break;

    case( kOK ):
    case( kUnEval ): // Sometimes it could be asked also during the computation
     upper_bound = Highs_getObjectiveValue( highs );
     upper_bound += constant_value;
     break;

    // if the algorithm has been stopped, the value of the solution it has is
    // not an upper bound: that of a MIP is the dual bound of the search, and
    // an LP stopped has none
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     upper_bound = stopped_dual_bound( Inf< OFValue >() );
     break;

    default:  // Same as above
     upper_bound = Inf< OFValue >();
    }
   break;

  // Sense not defined
  default:
   throw( std::runtime_error(
              "HiGHSMILPSolver::get_ub: Objective type not yet defined" ) );
  }

 return( safe_bound_or( upper_bound , false ) );
 }

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );

 if( f_cert_answer )  // the kept solution, if it is optimal
  return( f_cert_answer == 1 );

 int sol_status , status;
 status = Highs_getIntInfoValue( highs , "primal_solution_status" ,
				 &sol_status );

 if( status == kHighsStatusError )
  throw( std::runtime_error(
             "HiGHSMILPSolver::has_var_solution: "
             "an error occurred in getting primal_solution_status "
             "with Highs_getIntInfoValue" ) );

 // the solution is feasible, or up to rounding [see RoundoffTol]
 if( ( sol_status == kHighsSolutionStatusFeasible ) || f_roundoff_optimum )
  return( true );
 else  // there is no solution information or the solution is not feasible
  return( false );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue HiGHSMILPSolver::get_var_value( void )
{
 int objsense;
 Highs_getObjectiveSense( highs , & objsense );

 switch( objsense ) {
  case( kHighsObjSenseMinimize ): return( get_ub() );
  case( kHighsObjSenseMaximize ): return( get_lb() );
  default:
   throw( std::runtime_error(
              "HiGHSMILPSolver::get_var_value: "
              "Objective type not yet defined" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::get_col_solution( std::vector< double > & x )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( f_cert_answer ) {  // the kept solution [see certify_bounds()]
  x.assign( f_cert.col_value.begin() ,
            f_cert.col_value.begin() + numcols );
  zero_backend_cols( x );  // the columns of the back-end
  return;
  }

 int primal_sol_status;
 if( ( Highs_getIntInfoValue( highs , "primal_solution_status" ,
                              & primal_sol_status ) == kHighsStatusError ) ||
     ( primal_sol_status == kHighsSolutionStatusNone ) )
  throw( std::logic_error( "HiGHSMILPSolver::get_var_solution: "
                           "no solution available" ) );

 // sized as the model of HiGHS, which may have the slacks of the free rows
 // after the columns of the Block [see bind_free_rows()]
 x.resize( Highs_getNumCol( highs ) );
 std::vector< double > col_dual( x.size() );
 std::vector< double > row_value( Highs_getNumRow( highs ) );
 std::vector< double > row_dual( row_value.size() );

 int status;
 status = Highs_getSolution( highs , x.data() , col_dual.data() ,
                            row_value.data() , row_dual.data() );

 if( status == kHighsStatusError )
  throw( std::runtime_error(
             "HiGHSMILPSolver::get_col_solution: "
             "an error occurred in Highs_getSolution()" ) );

 x.resize( numcols );
 zero_backend_cols( x );  // the columns of the back-end
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 std::vector< double > x;
 get_col_solution( x );
 MILPSolver::write_var_solution( x , solc );
 }

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::has_var_direction( void )
{
 if( f_cert_answer )  // the basis is dual feasible
  return( false );

 int has_primal_ray = 0;
 
 Highs_getPrimalRay( highs , & has_primal_ray , nullptr );
 return( bool( has_primal_ray ) );
}

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::get_var_direction( Configuration * dirc )
{
 int has_primal_ray = 0;
 std::vector< double > col_value( Highs_getNumCol( highs ) );
  
 int status;
 status = Highs_getPrimalRay( highs , & has_primal_ray , col_value.data() );

 if( status == kHighsStatusError )
  throw( std::runtime_error(
             "HiGHSMILPSolver::get_var_direction: "
             "an error occurred in Highs_getPrimalRay()" ) );

 col_value.resize( numcols );
 MILPSolver::write_var_solution( col_value , dirc );
}

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );

 if( f_cert_answer )  // the duals of the kept basis, still feasible
  return( true );

 int dual_sol_status;
 Highs_getIntInfoValue( highs , "dual_solution_status" , & dual_sol_status );
 
 switch( dual_sol_status ) {
  case( kHighsSolutionStatusNone): // There is no solution information
    return( false );
  case( kHighsSolutionStatusInfeasible ): // The solution is not feasible.
   return( false );
  case( kHighsSolutionStatusFeasible ): // The solution is feasible.
   return( true );
  default:
   throw( std::runtime_error(
              "HiGHSMILPSolver::has_dual_solution: "
              "dual_solution_status not recognized" ) );
 }

 return( false );
 }

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::is_dual_feasible( void )
{
 if( f_cert_answer )  // the duals of the kept basis, still feasible
  return( true );

 int dual_sol_status;
 Highs_getIntInfoValue( highs , "dual_solution_status" , & dual_sol_status );
 
 switch( dual_sol_status ) {
  case( kHighsSolutionStatusNone): // There is no solution information
    return( false );
  case( kHighsSolutionStatusInfeasible ): // The solution is not feasible.
   return( false );
  case( kHighsSolutionStatusFeasible ): // The solution is feasible.
   return( true );
  default:
   throw( std::runtime_error(
              "HiGHSMILPSolver::is_dual_feasible: "
              "dual_solution_status not recognized" ) );
 }

 return( false );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( f_cert_answer ) {  // the duals of the kept basis [see certify_bounds()]
  std::vector< double > pi( f_cert.row_dual.begin() ,
                            f_cert.row_dual.begin() + numrows );
  std::vector< double > rc( f_cert.col_dual.begin() ,
                            f_cert.col_dual.begin() + numcols );
  MILPSolver::write_dual_solution( pi , rc , solc );
  return;
  }

 int dual_sol_status;
 if( ( Highs_getIntInfoValue( highs , "dual_solution_status" ,
                              & dual_sol_status ) == kHighsStatusError ) ||
     ( dual_sol_status == kHighsSolutionStatusNone ) )
  throw( std::logic_error( "HiGHSMILPSolver::get_dual_solution: "
                           "no dual solution available" ) );

 // sized as the model of HiGHS [see get_var_solution()]
 std::vector< double > col_value( Highs_getNumCol( highs ) );
 std::vector< double > col_dual( col_value.size() ); // == dj
 std::vector< double > row_value( Highs_getNumRow( highs ) );
 std::vector< double > row_dual( row_value.size() );  // == pi

 int status;
 status = Highs_getSolution( highs , col_value.data() , col_dual.data() ,
                            row_value.data() , row_dual.data() );

 if( status == kHighsStatusError )
  throw( std::runtime_error(
             "HiGHSMILPSolver::get_dual_solution: "
             "an error occurred in Highs_getSolution()" ) );

 row_dual.resize( numrows );
 col_dual.resize( numcols );

 // Call the method of the base class
 MILPSolver::write_dual_solution( row_dual , col_dual , solc );
}

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::has_dual_direction( void )
{
 if( f_cert_answer )  // the basis is dual feasible
  return( false );

 HighsInt has_dual_ray;
 Highs_getDualRay( highs , & has_dual_ray , nullptr );
 // after the interior point method HiGHS proves the infeasibility with no
 // ray at hand, and computes one only when it is given where to write it,
 // by solving an LP with the current options: the simplex method is asked
 // for that solve, the interior point method giving no ray
 if( ( ! has_dual_ray ) &&
     ( Highs_getModelStatus( highs ) == kHighsModelStatusInfeasible ) ) {
  std::vector< double > y( Highs_getNumRow( highs ) , 0 );
  char solver[ 512 ] = "";
  Highs_getStringOptionValue( highs , "solver" , solver );
  Highs_setStringOptionValue( highs , "solver" , "simplex" );
  Highs_getDualRay( highs , & has_dual_ray , y.data() );
  Highs_setStringOptionValue( highs , "solver" , solver );
  }
 return( bool( has_dual_ray ) );
}

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::get_dual_direction( Configuration * dirc )
{
 // sized as the model of HiGHS, which is what HiGHS writes into them
 const HighsInt ncol = Highs_getNumCol( highs );
 const HighsInt nrow = Highs_getNumRow( highs );
 std::vector< double > y( nrow , 0 );
 std::vector< double > dj( ncol , 0 );

 HighsInt has_dual_ray;

 // We are searching a Farkas certificate y so that:
 // y' * A * x >= y' * b
 //   If it is a <= constraint then y[ i ] <= 0 holds;
 //   If it is a >= constraint then y[ i ] >= 0 holds.

 if( Highs_getDualRay( highs , & has_dual_ray , y.data() ) ==
     kHighsStatusError )
  throw( std::runtime_error(
             "HiGHSMILPSolver::get_dual_direction: "
             "an error occurred in getting Farkas certificate" ) );

 // Highs_getDualRay gives the direction and nothing else, so the value the
 // dual objective takes along it is left unset and has_dual_direction_value()
 // reports that this Solver does not have it

 // the multipliers of the columns are those of the ray of the homogeneous
 // system, - A' y
 if( ncol > 0 ) {
  const HighsInt nnz = Highs_getNumNz( highs );
  std::vector< double > cost( ncol ) , lb( ncol ) , ub( ncol ) , val( nnz );
  std::vector< HighsInt > start( ncol ) , index( nnz );
  HighsInt got_col , got_nz;
  if( Highs_getColsByRange( highs , 0 , ncol - 1 , & got_col , cost.data() ,
                            lb.data() , ub.data() , & got_nz , start.data() ,
                            index.data() , val.data() ) == kHighsStatusError )
   throw( std::runtime_error(
              "HiGHSMILPSolver::get_dual_direction: "
              "unable to get the columns with Highs_getColsByRange()" ) );

  for( HighsInt j = 0 ; j < ncol ; ++j ) {
   const HighsInt end = ( j + 1 < ncol ) ? start[ j + 1 ] : got_nz;
   double aty = 0;
   for( HighsInt k = start[ j ] ; k < end ; ++k )
    aty += val[ k ] * y[ index[ k ] ];
   dj[ j ] = - aty;
   }
  }

 y.resize( numrows , 0 );
 dj.resize( numcols , 0 );

 // Call the method of the base class
 MILPSolver::write_dual_solution( y , dj , dirc , true );
}

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::write_lp( const std::string & filename )
{
 pass_hessian( "write_lp" );

 // the format is chosen from the extension of the file, so a name that has
 // none is written as an LP
 std::string name = filename;
 if( name.find_last_of( '.' ) == std::string::npos )
  name += ".lp";

 write_model( name );
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::get_nodes( void ) const
{
 int64_t nodecnt;
 Highs_getInt64InfoValue( highs , "mip_node_count" , & nodecnt );
 return( (int)nodecnt );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::var_modification( const VariableMod * mod )
{
 bool was_mip = int_vars > 0;  // was a MIP before the change

 // call the method of MILPSolver to update dictionaries (and int_vars)
 MILPSolver::var_modification( mod );

 bool is_mip = int_vars > 0;  // is a MIP after the change

 auto var = static_cast< const ColVariable * >( mod->variable() );
 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the Variable is not (yet) there (?)
  return;                   // nothing to do
        
 // react to changes in the integrality - - - - - - - - - - - - - - - - - - -
 if( ColVariable::is_integer( mod->old_state() ) !=
     ColVariable::is_integer( mod->new_state() ) ) {

  // construct new variable type
  char new_ctype;
  double lb, ub; // if is binary, we have to set lhs and rhs to [0,1]
  if( var->is_integer() && ( ! relax_int_vars ) )
   // Integer or Binary
   new_ctype = kHighsVarTypeInteger;
  else
   new_ctype = kHighsVarTypeContinuous;  // Continuous

  Highs_changeColIntegrality( highs , idx , new_ctype );
  }   // end( if( new integrality != old integrality ) )

 // react to fix / unfix- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( Variable::is_fixed( mod->old_state() ) !=
     Variable::is_fixed( mod->new_state() ) ) {
  if( Variable::is_fixed( mod->new_state() ) ) {  // fix the variable
    std::array< double , 1 > bd = { var->get_value() };
    Highs_changeColBounds( highs , idx , bd[ 0 ] , bd[ 0 ] );
    }
   else {                                         // un fix the variable
    auto bd = HiGHSMILPSolver::get_problem_bounds( *var );
    Highs_changeColBounds( highs , idx , bd[ 0 ] , bd[ 1 ] );
    }
  }
 }  // end( HiGHSMILPSolver::var_modification )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::objective_modification( const ObjectiveMod * mod )
{
 // call the method of MILPSolver to update sense direction
 MILPSolver::objective_modification( mod );

 /* ObjectiveMod class does not include any modification types except
  * for eSetMin and eSetMax.
  * To change OF coefficients, a FunctionMod must be used. */

 switch( mod->type() ) {
  case( ObjectiveMod::eSetMin ):
   Highs_changeObjectiveSense( highs , kHighsObjSenseMinimize );
   break;
  case( ObjectiveMod::eSetMax ):
   Highs_changeObjectiveSense( highs , kHighsObjSenseMaximize );
   break;
  default:
   throw( std::invalid_argument(
              "HiGHSMILPSolver::objective_modification: "
              "invalid type of ObjectiveMod" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::const_modification( const ConstraintMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::const_modification( mod );

 /* To change the coefficients, a FunctionMod must be used. */

 auto * con = memo_cast< FRowConstraint * >( mod->constraint() );
 if( ! con )  // this should not happen
  return;     // but in case, nothing to do

 int index = index_of_constraint( con );
 if( index == Inf< int >() )  // the FRowConstraint is not (yet?) there
  return;                     // nothing to do
 double rhs, lhs;
 double rngval;

 RowConstraint::RHSValue con_lhs = NAN;
 RowConstraint::RHSValue con_rhs = NAN;

 switch( mod->type() ) {
  case( ConstraintMod::eRelaxConst ):
    // In order to relax the constraint all we do is set both
    // lhs and rhs to infinity

    rhs = kHighsInf;
    lhs = -kHighsInf;
    Highs_changeRowBounds( highs , index , lhs , rhs );
    break;

  case( ConstraintMod::eEnforceConst ):
  case( RowConstraintMod::eChgLHS ):
  case( RowConstraintMod::eChgRHS ):
  case( RowConstraintMod::eChgBTS ):
   // In order to enforce a relaxed constraint all we need to do is
   // reverse the process of relaxing it, by changing the lhs and
   // the rhs back to the original form of the constraint.
   // Moreover, for the way the LP vectors are built, handling
   // LHS/RHS/BTS cases separately is not worth it.

   con_lhs = con->get_lhs();
   con_rhs = con->get_rhs();

   if( con_lhs == con_rhs ) {
    lhs = con_rhs;
    rhs = con_rhs;
    }
   else
    if( con_lhs == -Inf< double >() ) {
     lhs = -kHighsInf;
     rhs = con_rhs;
     }
    else
     if( con_rhs == Inf< double >() ) {
      lhs = con_lhs;
      rhs = kHighsInf;
      }
     else {
      rhs = con_rhs;
      lhs = con_lhs;
      }
   
   Highs_changeRowBounds( highs , index , lhs , rhs );
   
   break;

  default:
   throw( std::invalid_argument(
              "HiGHSMILPSolver::const_modification: "
              "invalid type of ConstraintMod" ) );
  }
 }  // end( HiGHSMILPSolver::const_modification )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::bound_modification( const OneVarConstraintMod * mod )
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

 // fixed variables are implemented in HiGHSMILPSolver by changing the bounds;
 // therefore, actual changes of the bounds are ignored here. note that we
 // are assuming the new bounds do not make the fixed value of the variable
 // unfeasible, as this would make the whole problem unfeasible
 if( var->is_fixed() )
  return;

 auto vi = index_of_variable( var );
 if( vi == Inf< int >() )  // the ColVariable has been removed
  return;                  // is strange, but there is nothing to do

 // There is no need of switch based on the type of the modification,
 // because in HiGHSMILPSolver we have always to set both lhs and rhs.
 // However, we do this in order to check if the modification is an
 // actual recognized one.

 auto bd = HiGHSMILPSolver::get_problem_bounds( *var );
 switch( mod->type() ) {
  case( RowConstraintMod::eChgLHS ):
  case( RowConstraintMod::eChgRHS ): 
  case( RowConstraintMod::eChgBTS ): 
      Highs_changeColBounds( highs , vi , bd[ 0 ] , bd[ 1 ] );
      break;

  default:
   throw( std::invalid_argument(
              "HiGHSMILPSolver::bound_modification: "
              "invalid type of OneVarConstraintMod" ) );
  }
 }  // end( HiGHSMILPSolver::bound_modification )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::write_col_bounds( const ColVariable & var )
{
 auto vi = index_of_variable( & var );
 if( vi == Inf< int >() )
  return( false );
 if( var.is_fixed() )  // the fixed value wins [see var_modification()]
  return( true );
 auto bd = HiGHSMILPSolver::get_problem_bounds( var );
 Highs_changeColBounds( highs , vi , bd[ 0 ] , bd[ 1 ] );
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::add_columns( const std::vector< Variable * > & vars ,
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

 const Index k = vars.size();

 // the entries, bucketed by column with a counting sort that keeps them in
 // the order they were issued; an entry of a Constraint that is not (yet?)
 // there is skipped, which is what the handler does with it one by one
 std::vector< int > erow( econs.size() );
 std::vector< HighsInt > start( k + 1 , 0 );
 for( Index e = 0 ; e < econs.size() ; ++e )
  if( ( erow[ e ] = index_of_constraint( econs[ e ] ) ) < Inf< int >() )
   ++start[ evars[ e ] + 1 ];

 for( Index j = 0 ; j < k ; ++j )
  start[ j + 1 ] += start[ j ];

 std::vector< std::pair< HighsInt , double > > ent( start[ k ] );
 std::vector< HighsInt > next( start.begin() , start.end() - 1 );
 for( Index e = 0 ; e < econs.size() ; ++e ) {
  if( erow[ e ] == Inf< int >() )
   continue;

  double value = evals[ e ];

  ent[ next[ evars[ e ] ]++ ] = { erow[ e ] , value };
  }

 // Highs_addCols() refuses a row repeated in a column, where a change of
 // coefficient keeps the last value written: each column is ordered by row,
 // keeping the order of issue among equal rows, and the last one of a row
 // is kept, unless it is a zero, which leaves no entry
 std::vector< HighsInt > index;
 std::vector< double > value;
 index.reserve( ent.size() );
 value.reserve( ent.size() );
 for( Index j = 0 ; j < k ; ++j ) {
  const auto beg = ent.begin() + start[ j ];
  const auto end = ent.begin() + start[ j + 1 ];
  std::stable_sort( beg , end , []( const auto & a , const auto & b ) {
                                 return( a.first < b.first ); } );
  start[ j ] = HighsInt( index.size() );
  for( auto it = beg ; it != end ; ++it )
   if( ( ( it + 1 ) == end ) || ( ( it + 1 )->first != it->first ) )
    if( it->second != 0 ) {
     index.push_back( it->first );
     value.push_back( it->second );
     }
  }
 start.pop_back();

 // the columns, with their entries, costs, bounds and types, all at once
 std::vector< const ColVariable * > cvars( k );
 for( Index i = 0 ; i < k ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 append_columns( cvars , cost , start , index , value );

 return( true );

 }  // end( HiGHSMILPSolver::add_columns )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::remove_columns( const std::vector< Variable * > & vars ,
                                      const GroupModification * gmod )
{
 // deleting the column takes its coefficients away with it, so not one of
 // the rows it appears in is touched
 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 remove_dynamic_variables( cvars );

 return( true );

 }  // end( HiGHSMILPSolver::remove_columns )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::change_coefficients(
                          const std::vector< const FunctionMod * > & mods )
{
 // nothing is written until the whole group has been read, so that a group
 // that turns out not to be a plain change of coefficients can still be
 // handed back to the one-by-one path
 std::vector< int > rows , cols;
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
     double value = cp[ idx ].second *
                    constraints_weight( cp[ idx ].first , con );

     rows.push_back( row );
     cols.push_back( index_of_variable( var ) );
     vals.push_back( value );
     }

   continue;
   }

  if( memo_cast< const Objective * >( obs ) ) {
   // Objective deltas describe queued changes, not the live Function state.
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

 // HiGHS has no set-based call for the entries of the matrix, so those go
 // one at a time, in the order they were issued
 for( Block::Index i = 0 ; i < rows.size() ; ++i )
  Highs_changeCoeff( highs , rows[ i ] , cols[ i ] , vals[ i ] );

 if( ! ocols.empty() ) {
  // the old cost of a column is read once for the whole group, and the
  // deltas of a column the group touches more than once are summed: the
  // result is the one the Modification give one at a time, where each of
  // them reads back what the previous one has written
  change_obj_costs( ocols , odeltas , true );
  }

 return( true );

 }  // end( HiGHSMILPSolver::change_coefficients )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::change_variables(
                          const std::vector< const VariableMod * > & mods )
{
 // a change of integrality is one call per column anyway, and it has to be
 // executed in the order it comes with the fixings: the batch is refused
 for( auto mod : mods )
  if( ColVariable::is_integer( mod->old_state() ) !=
      ColVariable::is_integer( mod->new_state() ) )
   return( false );

 // the set has to be ordered and without repetitions, which is what the map
 // does; a column named twice keeps the last state, exactly as it does when
 // the Modification arrive one by one [see Highs_changeColsBoundsBySet()]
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
   bnds[ vi ] = { var->get_value() , var->get_value() };
  else                                          // give its bounds back
   bnds[ vi ] = HiGHSMILPSolver::get_problem_bounds( *var );
  }

 if( bnds.empty() )
  return( true );

 std::vector< int > idxs;
 std::vector< double > lo , up;
 idxs.reserve( bnds.size() );
 lo.reserve( bnds.size() );
 up.reserve( bnds.size() );
 for( const auto & el : bnds ) {
  idxs.push_back( el.first );
  lo.push_back( el.second[ 0 ] );
  up.push_back( el.second[ 1 ] );
  }

 Highs_changeColsBoundsBySet( highs , idxs.size() , idxs.data() , lo.data() ,
                              up.data() );

 return( true );

 }  // end( HiGHSMILPSolver::change_variables )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::change_bounds(
                   const std::vector< const OneVarConstraintMod * > & mods )
{
 // the bounds of a column are written as a pair, so the last word on a
 // column the group touches more than once is the one that goes out, and
 // the set has to be ordered and without repetitions [see
 // Highs_changeColsBoundsBySet()]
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

  // a fixed Variable has its bounds used to fix it, so a change of the
  // bounds is ignored, exactly as it is one by one [see bound_modification()]
  if( var->is_fixed() )
   continue;

  auto vi = index_of_variable( var );
  if( vi == Inf< int >() )  // the ColVariable has been removed
   continue;

  bnds[ vi ] = HiGHSMILPSolver::get_problem_bounds( *var );
  }

 if( bnds.empty() )
  return( true );

 std::vector< int > idxs;
 std::vector< double > lo , up;
 idxs.reserve( bnds.size() );
 lo.reserve( bnds.size() );
 up.reserve( bnds.size() );
 for( const auto & el : bnds ) {
  idxs.push_back( el.first );
  lo.push_back( el.second[ 0 ] );
  up.push_back( el.second[ 1 ] );
  }

 Highs_changeColsBoundsBySet( highs , idxs.size() , idxs.data() , lo.data() ,
                              up.data() );

 return( true );

 }  // end( HiGHSMILPSolver::change_bounds )

/*--------------------------------------------------------------------------*/

bool HiGHSMILPSolver::change_sides(
                      const std::vector< const RowConstraintMod * > & mods )
{
 // as for the bounds, the sides of a row are written as a pair and the set
 // has to be ordered and without repetitions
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

  auto con_lhs = con->get_lhs();
  auto con_rhs = con->get_rhs();

  double lhs , rhs;
  if( con_lhs == con_rhs ) {
   lhs = con_rhs;
   rhs = con_rhs;
   }
  else
   if( con_lhs == -Inf< double >() ) {
    lhs = -kHighsInf;
    rhs = con_rhs;
    }
   else
    if( con_rhs == Inf< double >() ) {
     lhs = con_lhs;
     rhs = kHighsInf;
     }
    else {
     lhs = con_lhs;
     rhs = con_rhs;
     }

  sides[ index ] = { lhs , rhs };
  }

 if( sides.empty() )
  return( true );

 std::vector< int > idxs;
 std::vector< double > lo , up;
 idxs.reserve( sides.size() );
 lo.reserve( sides.size() );
 up.reserve( sides.size() );
 for( const auto & el : sides ) {
  idxs.push_back( el.first );
  lo.push_back( el.second[ 0 ] );
  up.push_back( el.second[ 1 ] );
  }

 Highs_changeRowsBoundsBySet( highs , idxs.size() , idxs.data() , lo.data() ,
                              up.data() );

 return( true );

 }  // end( HiGHSMILPSolver::change_sides )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::objective_function_modification(
                                                     const FunctionMod * mod )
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
                "HiGHSMILPSolver: unknown type of C05FunctionModLinRngd" ) );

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
    if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
     cidx.push_back( idx );
     delta.push_back( w * modl->delta()[ i ] );
     }
    }

   change_obj_costs( cidx , delta , true );
   return;
  }

  if( memo_cast< const DQuadFunction * >( f ) ) {
   // quadratic objective function

   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
                "HiGHSMILPSolver: unknown type of C05FunctionModLinRngd" ) );

   std::vector< int > cidx;
   std::vector< double > delta;
   cidx.reserve( modl->vars().size() );
   delta.reserve( modl->vars().size() );

   // we exploit the delta() vector of C05FunctionModLin, giving the difference
   // between the new and the old value of the linear coefficient, to update
   // the objective values without having to recompute them: since they are
   // (potentially) a sum of terms, recomputing them would require fetching
   // back all the terms, while the delta() can just be applied to the sum;
   // every delta is applied in queue order, also that of a Variable that a
   // later Modification has removed from the Function, and only a Variable
   // no longer in the model has no column to change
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

  // This should never happen
  throw( std::invalid_argument(
             "HiGHSMILPSolver: unknown type of Objective Function" ) );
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
               "HiGHSMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Objective Function" ) );

   constant_value += w * shift;
   return;
   }

  if( ! memo_cast< const DQuadFunction * >( f ) )  // a QuadFunction too
    throw( std::logic_error(
               "HiGHSMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Linear Objective" ) );

  if( auto modld = memo_cast< const DQuadFunctionModRngd * >( modl ) ;
      modld || memo_cast< const DQuadFunctionModSbst * >( modl ) ) {
   // we exploit the delta() vector of DQuadFunctionModRngd/Sbst, giving the
   // difference between the new and the old value of both linear and
   // quadratic coefficient, to update the objective values without having
   // to recompute them: since they are (potentially) a sum of terms,
   // recomputing them would require fetching back all the terms, while the
   // delta() can just be applied to the sum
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
   cidx.reserve( vars->size() );
   delta.reserve( vars->size() );
   auto dcoeffit = delta_coeff->begin();

   for( auto v : *vars ) {
    auto c = index_of_variable( static_cast< const ColVariable * >( v ) );
    if( c < Inf< int >() ) {  // [see the linear case above]
     cidx.push_back( c );
     delta.push_back( w * std::get< 0 >( *dcoeffit ) );
     add_to_hessian( c , c , 2 * w * std::get< 1 >( *dcoeffit ) );
     }
    ++dcoeffit;
    }

   change_obj_costs( cidx , delta , true );
   return;
   }
  else if( auto modlq = memo_cast< const QuadFunctionModSbst * >( modl ) ) {
   // NOTE: in the actual version of QuadFunction, we expect to recieve one
   // coefficient at time for each Modification.
   c_Vec_p_Var vars = modlq->vars();
   if( vars.size() != 2 )
    throw( std::logic_error(
               "HiGHSMILPSolver::objective_function_modification: "
               "expected single coefficient Modification in "
               "QuadFunctionModSbst" ) );

   int idx1 = index_of_variable( static_cast< ColVariable * >( vars[ 0 ] ) );
   int idx2 = index_of_variable( static_cast< ColVariable * >( vars[ 1 ] ) );
   add_to_hessian( idx1 , idx2 , w * modlq->delta() );
   return;
   }
  else
    throw( std::logic_error(
               "HiGHSMILPSolver: unknown type of *QuadFunctionMod*" ) );
 }

 // Fallback method - Update all costs
 // --------------------------------------------------------------------------
 // reload_objective( f );

 }  // end( HiGHSMILPSolver::objective_function_modification )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::set_linear_objective(
					   const std::vector< double > & obj )
{
 if( obj.empty() )
  return;
 if( Highs_changeColsCostByRange( highs , 0 , HighsInt( obj.size() ) - 1 ,
				  obj.data() ) == kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::set_linear_objective: "
			     "Highs_changeColsCostByRange failed" ) );
 if( col_cost.size() < obj.size() )
  col_cost.resize( obj.size() , 0 );
 std::copy( obj.begin() , obj.end() , col_cost.begin() );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::set_reserved_coefs( const std::vector< int > & rows ,
					  const std::vector< int > & cols ,
					  const std::vector< double > & vals )
{
 for( std::size_t k = 0 ; k < rows.size() ; ++k )
  if( Highs_changeCoeff( highs , rows[ k ] , cols[ k ] , vals[ k ] ) ==
      kHighsStatusError )
   throw( std::runtime_error( "HiGHSMILPSolver::set_reserved_coefs: "
			      "Highs_changeCoeff failed" ) );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::set_reserved_rhs( const std::vector< int > & rows ,
					const std::vector< double > & rhs )
{
 const auto n = rows.size();
 std::vector< HighsInt > r( rows.begin() , rows.end() );
 std::vector< double > lo( n , -kHighsInf ) , up( n );
 for( std::size_t k = 0 ; k < n ; ++k )
  up[ k ] = rhs[ k ] == Inf< double >() ? kHighsInf : rhs[ k ];
 if( Highs_changeRowsBoundsBySet( highs , HighsInt( n ) , r.data() ,
				  lo.data() , up.data() ) ==
     kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::set_reserved_rhs: "
			     "Highs_changeRowsBoundsBySet failed" ) );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::set_reserved_col_bounds(
				       const std::vector< int > & cols ,
				       const std::vector< double > & lb ,
				       const std::vector< double > & ub )
{
 const auto n = cols.size();
 std::vector< HighsInt > c( cols.begin() , cols.end() );
 std::vector< double > lo( n ) , up( n );
 for( std::size_t k = 0 ; k < n ; ++k ) {
  lo[ k ] = lb[ k ] == -Inf< double >() ? -kHighsInf : lb[ k ];
  up[ k ] = ub[ k ] == Inf< double >() ? kHighsInf : ub[ k ];
  }
 if( Highs_changeColsBoundsBySet( highs , HighsInt( n ) , c.data() ,
				  lo.data() , up.data() ) ==
     kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::set_reserved_col_bounds: "
			     "Highs_changeColsBoundsBySet failed" ) );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::set_quadratic_objective(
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

void HiGHSMILPSolver::set_matrix_coefficients(
		       const std::vector< const FRowConstraint * > & rows ,
		       const std::vector< int > & cols ,
		       const std::vector< double > & vals )
{
 for( std::size_t i = 0 ; i < rows.size() ; ++i ) {
  const auto row = index_of_constraint( rows[ i ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there
   continue;
  if( Highs_changeCoeff( highs , row , cols[ i ] , vals[ i ] ) ==
      kHighsStatusError )
   throw( std::runtime_error( "HiGHSMILPSolver::set_matrix_coefficients: "
			      "Highs_changeCoeff failed" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::constraint_function_modification(
                                                      const FunctionMod *mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::constraint_function_modification( mod );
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
             "HiGHSMILPSolver::constraint_function_modification: "
             "unexpected *C05FunctionModLin* from FRowConstraint" ) );

 Subset idxs;
 if( auto modlr = memo_cast< const C05FunctionModLinRngd * >( modl ) )
  idxs = lf->map_index( modl->vars() , modlr->range() );
 else
  if( auto modls = memo_cast< const C05FunctionModLinSbst * >( modl ) )
   idxs = lf->map_index( modl->vars() , modls->subset() );
  else
   throw( std::logic_error(
              "HiGHSMILPSolver::constraint_function_modification: "
              "unknown type of C05FunctionModLinRngd" ) );

 auto idxit = idxs.begin();
 auto & cp = lf->get_v_var();

 for( auto v :  modl->vars() )
  if( auto idx = *( idxit++ ) ; idx < Inf< Index >() ) {
   double value = cp[ idx ].second *
                  constraints_weight( cp[ idx ].first , con );
   int var_idx = index_of_variable( static_cast< const ColVariable * >( v ) );

   Highs_changeCoeff( highs, row , var_idx , value );
   }

 // Fallback method - Reload all coefficients
 // --------------------------------------------------------------------------
 // reload_constraint( lf );

 }  // end( HiGHSMILPSolver::constraint_function_modification )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::objective_fvars_modification(
                                                  const FunctionModVars *mod )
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
             "HiGHSMILPSolver: this type of FunctionModVars is not handled"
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
 // structure of [ HiGHS ]MILPSolver since the Modification are managed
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
               "HiGHSMILPSolver: invalid LinearFunction addition" ) );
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
    indices.push_back( idx );
    // Legacy removals without a delta keep the previous zeroing behaviour.
    values.push_back( delta ? w * ( *delta )[ i ] : 0.0 );
    }
   }

  change_obj_costs( indices , values , delta != nullptr , ! mod->added() );
  return;
  }

 if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
  // Quadratic objective function modification

  if( ! mod->added() ) {  // the Variable leave the Objective, and so does
   // every term they appear in, but for the coefficients that the other
   // Objective give them
   for( auto v : mod->vars() )
    if( auto idx = index_of_variable( static_cast< const ColVariable * >( v ) )
        ; idx < Inf< int >() ) {
     for( int j = 0 ; j < idx ; ++j )  // the diagonal goes below
      set_hessian( idx , j , 0 );
     for( int i = idx + 1 ; i < int( q_hessian.size() ) ; ++i )
      set_hessian( i , idx , 0 );
     }

   remove_from_objective( mod );
   return;
   }

  auto modq = memo_cast< const QuadFunctionModVarsAddd * >( mod );
  if( ! modq )
   // This should never happen
   throw( std::invalid_argument(
              "HiGHSMILPSolver: unexpected type of Objective Function "
              "Modification" ) );

  // we exploit the od_terms() vector of QuadFunctionModVarsAddd, giving the
  // sum between the new and the old value of the quadratic coefficient, to
  // update the objective values without having to recompute them
  for( auto t : modq->od_terms() ) {
   auto var1 = qf->get_active_var( std::get< 0 >( t ) );
   auto var2 = qf->get_active_var( std::get< 1 >( t ) );
   int idx1 = index_of_variable( static_cast< const ColVariable * >( var1 ) );
   int idx2 = index_of_variable( static_cast< const ColVariable * >( var2 ) );
   if( ( idx1 < Inf< int >() ) && ( idx2 < Inf< int >() ) )
    add_to_hessian( idx1 , idx2 , ( w * std::get< 2 >( t ) ) );
   }
  // Here we don't need any return, as we know that any QuadFunction
  // derives from a DQuadFunction
  }

 if( memo_cast< const DQuadFunction * >( f ) ) {
  // Separable quadratic objective function modification

  if( ! mod->added() ) {  // the Variable leave the Objective of f
   remove_from_objective( mod );
   return;
   }

  auto modq = memo_cast< const DQuadFunctionModVarsAddd * >( mod );
  if( ! modq )
   // This should never happen
   throw( std::invalid_argument(
              "HiGHSMILPSolver: unexpected type of Objective Function "
              "Modification" ) );

  // we exploit the coeff() vector of DQuadFunctionModVarsAddd, giving the sum
  // between the new and the old value of both the linear and quadratic
  // coefficient, to update the objective values without having to recompute
  // them: since they are (potentially) a sum of terms, recomputing them
  // would require fetching back all the terms, while the coeff() can just be
  // applied to the sum
  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
   auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
   if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
    indices.push_back( idx );
    values.push_back( w * modq->coeff()[ i ].first );
    add_to_hessian( idx , idx , w * 2 * modq->coeff()[ i ].second );
    }
   }

  change_obj_costs( indices , values , true );
  return;
  }

 // This should never happen
 throw( std::invalid_argument(
            "HiGHSMILPSolver::objective_fvars_modification: "
            "unknown type of Objective Function" ) );

 }  // end( HiGHSMILPSolver::objective_fvars_modification )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::remove_from_objective( const FunctionModVars * mod )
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
   if( d[ 1 ] != 0 )
    add_to_hessian( idx , idx , 2 * d[ 1 ] );
   didx.push_back( idx );
   dval.push_back( d[ 0 ] );
   }
  }
 change_obj_costs( didx , dval , true , true );
 change_obj_costs( aidx , aval , false );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::constraint_fvars_modification(
						const FunctionModVars * mod )
{
 // this is called in response to Variable being added to / removed from the
 // Constraint; however, note that all Variable are supposed to exist at the
 // time this is called, so index_of_variable() is always correct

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
             "HiGHSMILPSolver: this type of FunctionModVars is not handled"
				) );

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )  // non-FRowConstraint Mods are silently ignored
  return;

 auto cidx = index_of_constraint( con );
 if( cidx == Inf< int >() )
  return;

 // while changing the coefficients, we have to be careful about the fact
 // that Modification are managed asynchronously with the model changes
 // although the added/removed Variable do exist in the internal data
 // structure of [ HiGHS ]MILPSolver since the Modification are managed
 // strictly in arrival order, they may no longer exist in the model;
 // more to the point, they may no longer be active in the LinearFunction

 // get indices and coefficients
 for( auto v : mod->vars() ) {
  auto var = static_cast< const ColVariable * >( v );
  if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() ) {
   const double value = mod->added() ? added_coefficient( *lf , var , con )
                                     : 0;
   Highs_changeCoeff( highs , cidx , vidx , value );
   }
  }
 }  // end( HiGHSMILPSolver::constraint_fvars_modification )

/*----------------------------------------------------------------------------

void HiGHSMILPSolver::dynamic_modification( const BlockModAD * mod )
{
 MILPSolver::dynamic_modification( mod );
 }

----------------------------------------------------------------------------*/

void HiGHSMILPSolver::add_dynamic_constraint( const FRowConstraint * con )
{
 // call the method of MILPSolver to update the dictionaries (only)
 MILPSolver::add_dynamic_constraint( con );

 auto lf = memo_cast< const LinearFunction * >( con->get_function() );
 if( ! lf )
  throw( std::invalid_argument(
            "HiGHSMILPSolver::add_dynamic_constraint: "
            "the FRowConstraint is not linear" ) );

 const int nzcnt = lf->get_num_active_var();
 std::vector< int > rmatind;
 rmatind.reserve( nzcnt );
 std::vector< double > rmatval;
 rmatval.reserve( nzcnt );

 // gather the row in CSR form via the shared base-class helper; the row
 // mostly goes along the columns [see index_of_variable()]
 ColumnHint hint;
 scatter_lf_to_csr( lf ,
                    [ this , & hint ]( const ColVariable * v ) {
                     return( index_of_variable( v , hint ) );
                     } ,
                    rmatind , rmatval );

 // decode the (lhs, rhs) pair into HiGHS' native double-sided format
 // (lhs <= a.x <= rhs). Equality row -> lhs = rhs; "<=" -> lhs = -kHighsInf;
 // ">=" -> rhs = +kHighsInf; ranged row -> finite (lhs, rhs)
 auto con_lhs = con->get_lhs();
 auto con_rhs = con->get_rhs();
 double lhs , rhs;

 if( con_lhs == con_rhs ) {
  lhs = con_lhs;
  rhs = con_rhs;
  }
 else
  if( con_lhs == -Inf< double >() ) {
   lhs = -kHighsInf;
   rhs = con_rhs;
   }
  else
   if( con_rhs == Inf< double >() ) {
    lhs = con_lhs;
    rhs = kHighsInf;
    }
   else {
    lhs = con_lhs;
    rhs = con_rhs;
    }

 Highs_addRow( highs , lhs , rhs , int( rmatind.size() ) ,
               rmatind.data() , rmatval.data() );

 }  // end( HiGHSMILPSolver::add_dynamic_constraint )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // build the CSR matrix for Highs_addRows. Unlike CPLEX / Gurobi the
 // HiGHS interface natively supports double-sided rows (lhs <= a.x <=
 // rhs), so a single pass over `cons` is enough: equality / one-sided
 // inequality / ranged rows all map to the same (lhs[], rhs[], starts[],
 // index[], value[]) layout
 const int n = int( cons.size() );
 std::vector< double > lhs;
 lhs.reserve( n );
 std::vector< double > rhs;
 rhs.reserve( n );
 std::vector< int > starts;
 starts.reserve( n );
 std::vector< int > index;
 std::vector< double > value;

 // the rows mostly go along the columns [see index_of_variable()]
 ColumnHint hint;
 const auto idx_of = [ this , & hint ]( const ColVariable * v ) {
                      return( index_of_variable( v , hint ) );
                      };

 std::vector< const FRowConstraint * > batch;
 batch.reserve( n );

 for( auto * c : cons ) {
  if( ! c )
   continue;

  batch.push_back( c );
  auto lf = memo_cast< const LinearFunction * >( c->get_function() );
  if( ! lf )
   throw( std::invalid_argument(
             "HiGHSMILPSolver::add_dynamic_constraints: "
             "the FRowConstraint is not linear" ) );

  starts.push_back( int( index.size() ) );
  scatter_lf_to_csr( lf , idx_of , index , value );

  auto con_lhs = c->get_lhs();
  auto con_rhs = c->get_rhs();
  if( con_lhs == con_rhs ) {
   lhs.push_back( con_lhs );
   rhs.push_back( con_rhs );
   }
  else
   if( con_lhs == -Inf< double >() ) {
    lhs.push_back( -kHighsInf );
    rhs.push_back( con_rhs );
    }
   else
    if( con_rhs == Inf< double >() ) {
     lhs.push_back( con_lhs );
     rhs.push_back( kHighsInf );
     }
    else {
     lhs.push_back( con_lhs );
     rhs.push_back( con_rhs );
     }
  }
 const int nnz = int( index.size() );

 // the dictionaries of all the rows at once, in the order of the CSR
 // layout [see MILPSolver::register_dynamic_constraints()]
 register_dynamic_constraints( batch );

 Highs_addRows( highs , int( lhs.size() ) , lhs.data() , rhs.data() ,
                nnz , starts.data() , index.data() , value.data() );

 }  // end( HiGHSMILPSolver::add_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::add_dynamic_variable( const ColVariable * var )
{
 add_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::add_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 // the columns are born empty, with a zero cost
 append_columns( vars , {} , {} , {} , {} );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::append_columns(
                            const std::vector< const ColVariable * > & vars ,
                            const std::vector< double > & cost ,
                            const std::vector< HighsInt > & start ,
                            const std::vector< HighsInt > & index ,
                            const std::vector< double > & value )
{
 const HighsInt k = HighsInt( vars.size() );
 if( k == 0 )
  return;

 // the dictionaries, the counters and the bounds of all the columns at once
 register_dynamic_variables( vars );
 const HighsInt first = numcols - k;  // the index of the first new column

 std::vector< double > lbs( k ) , ubs( k );
 std::vector< HighsInt > ints;  // the new integer columns
 for( HighsInt i = 0 ; i < k ; ++i ) {
  auto var = vars[ i ];
  auto bd = HiGHSMILPSolver::get_problem_bounds( *var );
  fix_bounds( *var , bd );  // a Variable may come already fixed
  lbs[ i ] = bd[ 0 ];
  ubs[ i ] = bd[ 1 ];
  if( var->is_integer() && ( ! relax_int_vars ) )
   ints.push_back( first + i );
  }

 HighsInt status;
 if( cost.empty() && value.empty() )
  status = Highs_addVars( highs , k , lbs.data() , ubs.data() );
 else {
  const std::vector< double > zero( cost.empty() ? k : 0 , 0 );
  const std::vector< HighsInt > nostart( start.empty() ? k : 0 , 0 );
  status = Highs_addCols( highs , k ,
                          cost.empty() ? zero.data() : cost.data() ,
                          lbs.data() , ubs.data() , HighsInt( value.size() ) ,
                          start.empty() ? nostart.data() : start.data() ,
                          index.data() , value.data() );
  }

 if( status == kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::append_columns: "
                             "unable to add the columns" ) );

 // a new column is continuous, so only the integer ones are changed
 if( ! ints.empty() ) {
  const std::vector< HighsInt > type( ints.size() , kHighsVarTypeInteger );
  Highs_changeColsIntegralityBySet( highs , HighsInt( ints.size() ) ,
                                    ints.data() , type.data() );
  }

 if( cost.empty() )
  col_cost.resize( col_cost.size() + k , 0 );
 else
  col_cost.insert( col_cost.end() , cost.begin() , cost.end() );

 // the columns are born with no quadratic term, and HiGHS gives its own
 // Hessian, if any, as many empty columns: the copy follows
 q_hessian.resize( numcols );

 }  // end( HiGHSMILPSolver::append_columns )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::add_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::add_dynamic_bound( con );

 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )
  throw( std::logic_error(
             "HiGHSMILPSolver::add_dynamic_bound: "
             "added a bound on no Variable" ) );

 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )
  throw( std::logic_error(
             "HiGHSMILPSolver::add_dynamic_bound: "
             "added a bound on unknown Variable"
			   ) );

 auto bd = HiGHSMILPSolver::get_problem_bounds( *var );

 Highs_changeColBounds( highs , idx , bd[ 0 ] , bd[ 1 ] );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::remove_dynamic_constraint( const FRowConstraint * con )
{
 remove_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::remove_dynamic_constraints(
                         const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // the rows, with the indices of the model as it is now; HiGHS wants the
 // set strictly increasing
 std::vector< HighsInt > rows;
 rows.reserve( cons.size() );
 for( auto * con : cons ) {
  int index = index_of_dynamic_constraint( con );
  if( index == Inf< int >() )
   throw( std::runtime_error(
              "HiGHSMILPSolver::remove_dynamic_constraints: "
              "dynamic constraint not found" ) );
  rows.push_back( index );
  }
 std::sort( rows.begin() , rows.end() );
 rows.erase( std::unique( rows.begin() , rows.end() ) , rows.end() );

 Highs_deleteRowsBySet( highs , HighsInt( rows.size() ) , rows.data() );
 erase_sorted( f_rowname , rows );

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_constraints( cons );

 }  // end( HiGHSMILPSolver::remove_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::remove_dynamic_variable( const ColVariable * var )
{
 remove_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::remove_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 if( vars.empty() )
  return;

 // as in remove_dynamic_constraints()
 std::vector< HighsInt > cols;
 cols.reserve( vars.size() );
 for( auto * var : vars ) {
  int index = index_of_dynamic_variable( var );
  if( index == Inf< int >() )
   throw( std::runtime_error(
              "HiGHSMILPSolver::remove_dynamic_variables: "
              "dynamic variable not found" ) );
  cols.push_back( index );
  }
 std::sort( cols.begin() , cols.end() );
 cols.erase( std::unique( cols.begin() , cols.end() ) , cols.end() );

 delete_columns( cols );

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_variables( vars );

 }  // end( HiGHSMILPSolver::remove_dynamic_variables )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::delete_columns( const std::vector< HighsInt > & cols )
{
 if( cols.empty() )
  return;

 if( Highs_deleteColsBySet( highs , HighsInt( cols.size() ) , cols.data() )
     == kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::delete_columns: "
                             "unable to delete the columns" ) );

 // HiGHS takes the columns away from its costs and its Hessian, the copies
 // follow
 erase_sorted( col_cost , cols );
 erase_sorted( f_colname , cols );
 f_incumbent.clear();
 remove_hessian_columns( cols );
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::highs_add_fake_cols( int n )
{
 // the slacks of the free rows are the last columns of HiGHS until the
 // problem is loaded again [see bind_free_rows()]
 if( n_free_slacks > 0 )
  throw( std::logic_error( "HiGHSMILPSolver::highs_add_fake_cols: "
                           "the free rows have their slacks" ) );

 const int first = add_fake_cols( n );
 if( n <= 0 )
  return( first );

 const std::vector< double > zero( n , 0 );
 if( Highs_addVars( highs , n , zero.data() , zero.data() ) ==
     kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::highs_add_fake_cols: "
                             "unable to add the columns" ) );
 col_cost.resize( col_cost.size() + n , 0 );
 q_hessian.resize( numcols );
 return( first );
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::highs_add_fake_rows( int n )
{
 const int first = add_fake_rows( n );
 if( n <= 0 )
  return( first );

 const std::vector< double > lo( n , -kHighsInf ) , up( n , kHighsInf );
 const std::vector< HighsInt > start( n , 0 );
 const HighsInt none = 0;
 const double nil = 0;
 if( Highs_addRows( highs , n , lo.data() , up.data() , 0 , start.data() ,
                    & none , & nil ) == kHighsStatusError )
  throw( std::runtime_error( "HiGHSMILPSolver::highs_add_fake_rows: "
                             "unable to add the rows" ) );
 return( first );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::highs_remove_fake_cols( std::vector< int > & idx )
{
 std::sort( idx.begin() , idx.end() );
 idx.erase( std::unique( idx.begin() , idx.end() ) , idx.end() );
 for( auto j : idx )
  if( ! is_fake_col( j ) )
   throw( std::invalid_argument(
                        "HiGHSMILPSolver::highs_remove_fake_cols: column " +
                        std::to_string( j ) + " is not fake" ) );

 delete_columns( std::vector< HighsInt >( idx.begin() , idx.end() ) );
 remove_fake_cols( idx );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::highs_remove_fake_rows( std::vector< int > & idx )
{
 std::sort( idx.begin() , idx.end() );
 idx.erase( std::unique( idx.begin() , idx.end() ) , idx.end() );
 for( auto i : idx )
  if( ! is_fake_row( i ) )
   throw( std::invalid_argument(
                        "HiGHSMILPSolver::highs_remove_fake_rows: row " +
                        std::to_string( i ) + " is not fake" ) );

 const std::vector< HighsInt > rows( idx.begin() , idx.end() );
 if( ( ! rows.empty() ) &&
     ( Highs_deleteRowsBySet( highs , HighsInt( rows.size() ) ,
                              rows.data() ) == kHighsStatusError ) )
  throw( std::runtime_error( "HiGHSMILPSolver::highs_remove_fake_rows: "
                             "unable to delete the rows" ) );
 erase_sorted( f_rowname , rows );
 remove_fake_rows( idx );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::remove_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::remove_dynamic_bound( con );

 // note: this only works because remove_dynamic_constraint[ s ]() do *not*
 //       clear the removed OneVarConstraint, and therefore we can easily
 //       reconstruct which ColVariable it was about
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 int idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the ColVariable has been removed
  return;                   // is strange, but there is nothing to do

 auto bd = HiGHSMILPSolver::get_problem_bounds( *var );

 Highs_changeColBounds( highs , idx , bd[ 0 ] , bd[ 1 ] );
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::callback( const int callback_type ,
			       const HighsCallbackDataOut * data_out ,
			       HighsCallbackDataIn * data_in ) noexcept
{
 // an exception must not cross HiGHS: the first one is kept, and HiGHS is
 // asked to stop
 try {
  return( guts_of_callback( callback_type , data_out , data_in ) );
  }
 catch( ... ) {
  if( ! f_cb_failed.exchange( true ) )
   f_cb_exception = std::current_exception();
  if( data_in )
   data_in->user_interrupt = 1;
  return( 1 );
  }
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::guts_of_callback( const int callback_type ,
				       const HighsCallbackDataOut * data_out ,
				       HighsCallbackDataIn * data_in )
{
 // main switch: depending on callback_type - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 switch( callback_type ) {
  case( kHighsCallbackLogging ): break; /* Ignore Logging callback */
  case( kHighsCallbackSimplexInterrupt ): break; /* Ignore Simplex callback */
  case( kHighsCallbackIpmInterrupt ): break; /* Ignore IPM callback */
  case( kHighsCallbackMipLogging ): break; /* Ignore MIP Logging */
  case( kHighsCallbackMipInterrupt ):
   // Currently in MIP- - - - - - - - - - - - - - - - - - - - - - - -
   // check upper / lower bounds and in case stop

   // the incumbent and the bound are in the sense of the problem, but lack
   // the constant of the objective, which the cutoffs have
   double solv , bndv;
   solv = data_out->mip_primal_bound + constant_value;
   bndv = data_out->mip_dual_bound + constant_value;

   if( get_objsense() == 1 ) {
    // a minimization problem: solv is upper bound and bndv is lower bound
    if( solv >= 1e+75 )
     solv = Inf< double >();

    if( bndv <= - 1e+75 )
     bndv = - Inf< double >();
    else
     if( bndv >= 1e+75 )  // the search has proven the problem infeasible
      bndv = Inf< double >();

    // an infinite cutoff is none, which an infinite bound does not reach
    if( ( ( up_cut_off() < Inf< double >() ) && ( bndv >= up_cut_off() ) ) ||
        ( ( lw_cut_off() > - Inf< double >() ) &&
          ( solv <= lw_cut_off() ) ) ) {
     f_cutoff_stop = true;
     data_in->user_interrupt = 1;
     }
    }
   else {
    // a maximization problem: solv is lower bound and bndv is upper bound
    if( solv <= -1e+75 )
     solv = - Inf< double >();

    if( bndv >= 1e+75 )
     bndv = Inf< double >();
    else
     if( bndv <= - 1e+75 )  // the search has proven the problem infeasible
      bndv = - Inf< double >();

    if( ( ( up_cut_off() < Inf< double >() ) && ( solv >= up_cut_off() ) ) ||
        ( ( lw_cut_off() > - Inf< double >() ) &&
          ( bndv <= lw_cut_off() ) ) ) {
     f_cutoff_stop = true;
     data_in->user_interrupt = 1;
     }
    }
   if( follows_progress() )
    progress( solv , bndv , long( data_out->mip_node_count ) );
   break;
  case( kHighsCallbackMipImprovingSolution ):
   // a feasible solution has been found- - - - - - - - - - - - - - - - - - -
   if( ! ( CutSepPar & 4 ) )  // but we don't do lazy constraint separation
    // strange: this callback type should not be enabled but nothing to do
    break;              

   // this is a critical section where different GUROBI threads may compete
   // for access to the Block: ensure mutual exclusion
   std::unique_lock< std::mutex > cb_lock( f_callback_mutex );

   // ensure no interference from other threads (except GUROBI ones) by also
   // lock()-ing the Block
   // (both are given back also if an exception comes first)
   BlockLock lck( f_Block , f_id );
   if( ! lck )
    throw( std::runtime_error(
               "HiGHSMILPSolver: unable to lock the Block" ) );

   // get the feasible solution
   std::vector< double > x( numcols );
   x.assign(data_out->mip_solution, data_out->mip_solution + numcols);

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
    // Pushing the lazy constraints back into HiGHS from within a callback
    // is not supported by the public C API yet; once upstream exposes the
    // hook this is where the cuts would be injected.
    std::cerr << "WARNING: Detected a new lazy constraint during HiGHS "
      "callback but this feature is not supported yet" << std::endl;
    }
   break;
  } // end( main switch )- - - - - - - - - - - - - - - - - - - - - - - - - -

 return( 0 );
}

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::add_mip_starts( 
  std::vector< std::vector<int> > varidxs, 
  std::vector< std::vector<double> > varvalues )
{
 // Get number of starts
 int nstarts = varidxs.size();

 // HiGHS supports only one starting solution.
 if( nstarts > 1 )
  std::cout << "WARNING: HiGHS supports only one starting solution. "
   "Only the first one will be used." << std::endl;

 if( ( nstarts == 0 ) || varidxs[ 0 ].empty() )
  return;

 // the number of entries is that of the first start, not that of starts
 if( Highs_setSparseSolution( highs , varidxs[ 0 ].size() ,
			      varidxs[ 0 ].data() , varvalues[ 0 ].data() )
     != kHighsStatusError )
  f_mip_start = true;
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::perform_separation( Configuration * cfg ,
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
              "HiGHSMILPSolver: the Constraint is not linear" ) );

  auto nzcnt = lf->get_num_active_var();
  auto sz = rmatind.size();
  rmatind.resize( sz + nzcnt );
  rmatval.resize( sz + nzcnt );

  // get the coefficients to fill the matrix
  auto iit = rmatind.begin() + sz;
  auto vit = rmatval.begin() + sz;
  for( auto & el : lf->get_v_var() ) {
   *( iit++ ) = index_of_variable( el.first );
   *( vit++ ) = el.second * constraints_weight( el.first , con );
  }

  // get the bounds
  auto con_lhs = con->get_lhs();
  auto con_rhs = con->get_rhs();

  /* Placeholder: shape of the sense/rhs encoding to apply once HiGHS
     exposes a stable API for lazy-constraint injection during callbacks.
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

  rmatbeg.push_back( rmatind.size() ); */
  }  // end( for each row )

}  // end( HiGHSMILPSolver::perform_separation )

/*--------------------------------------------------------------------------*/

std::string HiGHSMILPSolver::highs_int_par_map( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ): return( "mip_max_nodes" );
  case( intMaxSol ):  return( "mip_max_improving_sols" );
  case( intLogVerb ): return( "output_flag" );
  case( intMaxThread ): return( "threads" );
  }

 // HiGHS options
 if( ( par >= intFirstHiGHSPar ) && ( par < intLastAlgParHiGHS ) ) {
  return( SMSpp_to_HiGHS_int_pars[ par - intFirstHiGHSPar ] );

  }

 return( "" );
 }

/*--------------------------------------------------------------------------*/

std::string HiGHSMILPSolver::highs_dbl_par_map( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ): return( "time_limit" );
  case( dblRelAcc ):  return( "mip_rel_gap" );
  case( dblAbsAcc ):  return( "mip_abs_gap" );
  case( dblRAccSol ): return( "NoPar" );
  case( dblAAccSol ): return( "NoPar" );
  case( dblFAccSol ): return( "primal_feasibility_tolerance" );
  case( dblIntFeasTol ): return( "mip_feasibility_tolerance" );
  }

 if( ( par >= dblFirstHiGHSPar ) && ( par < dblLastAlgParHiGHS ) )
  return( SMSpp_to_HiGHS_dbl_pars[ par - dblFirstHiGHSPar ] );

 return( "" );
 }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::set_par( idx_type par , int value )
{
 // intCutSepPar is now handled by MILPSolver base

 // mirror intLogVerb into MILPSolver::log_verbosity (for the LP cut
 // separation loop logging) before letting HiGHS consume it through the
 // mapping below
 if( par == intLogVerb )
  log_verbosity = value;

 std::string highs_opt = highs_int_par_map( par );
 if( highs_opt.size() > 0 ) {
  // NOTE: in SMS++ we treat both int and bool HiGHS options as int. Thus, it 
  // is important to retrieve the tybe before setting them
  int type;
  Highs_getOptionType( highs , highs_opt.data() , & type );
  switch( type ) {
    case( kHighsOptionTypeBool ): 
      Highs_setBoolOptionValue( highs , highs_opt.data() , value);
      break;
    case( kHighsOptionTypeInt ):
      Highs_setIntOptionValue( highs , highs_opt.data() , value);
      break;
    default:
      throw( std::logic_error(
                 "HiGHSMILPSolver::set_par: "
                 "Option type not int or bool in set_par( int )" ) );
   }
  return;
  }
 //else
  //throw( std::invalid_argument( "Parameter " + int_par_idx2str(par) + 
   //     " not correctly converted in HiGHS" ) );
  

 MILPRelaxationSolver::set_par( par, value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void HiGHSMILPSolver::set_par( idx_type par , double value )
{
 // Solver parameters explicitly mapped in HiGHS
 switch( par ) {
  case( dblUpCutOff ): UpCutOff = value; return;
  case( dblLwCutOff ): LwCutOff = value; return;
  }

 std::string highs_opt = highs_dbl_par_map( par );

 if( highs_opt.size() > 0 ) {
  if( highs_opt != "NoPar" ) {
   // a value out of the range of the option (a negative time limit, say)
   // is taken as the nearest end of the range: HiGHS would refuse it and
   // keep the previous one
   double cur , mn , mx , dflt;
   if( Highs_getDoubleOptionValues( highs , highs_opt.data() , & cur , & mn ,
                                    & mx , & dflt ) == kHighsStatusOk )
    value = std::clamp( value , mn , mx );
   Highs_setDoubleOptionValue( highs , highs_opt.data() , value );
   }
  
  return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void HiGHSMILPSolver::set_par( idx_type par , std::string && value )
{
 // set the solver log to a specific file
 if( par == strLogFileName ) {
  Highs_setStringOptionValue( highs , "log_file" , value.c_str() );
  return;
  }

 // HiGHS option
 if( ( par >= strFirstHiGHSPar ) && ( par < strLastAlgParHiGHS ) ) {
  std::string highs_opt = SMSpp_to_HiGHS_str_pars[ par - strFirstHiGHSPar ];
  Highs_setStringOptionValue( highs, highs_opt.data() , value.c_str() );
  return;
  }

 MILPRelaxationSolver::set_par( par, std::move( value ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void HiGHSMILPSolver::set_par( idx_type par , std::vector< int > && value )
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

void HiGHSMILPSolver::set_par( idx_type par ,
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

Solver::idx_type HiGHSMILPSolver::get_num_int_par( void ) const {
 return( MILPRelaxationSolver::get_num_int_par()
	 + intLastAlgParHiGHS - intLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type HiGHSMILPSolver::get_num_dbl_par( void ) const {
 return( MILPRelaxationSolver::get_num_dbl_par()
	 + dblLastAlgParHiGHS - dblLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type HiGHSMILPSolver::get_num_str_par( void ) const {
 return( MILPRelaxationSolver::get_num_str_par()
	 + strLastAlgParHiGHS - strLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type HiGHSMILPSolver::get_num_vint_par( void ) const {
 return( MILPSolver::get_num_vint_par()
	 + vintLastAlgParHiGHS - vintLastAlgParMILP );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type HiGHSMILPSolver::get_num_vstr_par( void ) const {
 return( MILPSolver::get_num_vstr_par()
	 + vstrLastAlgParHiGHS - vstrLastAlgParMILP );
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::get_dflt_int_par( idx_type par ) const
{
 // intCutSepPar is now handled by MILPSolver base

 std::string highs_opt = highs_int_par_map( par );
 if( highs_opt.size() > 0 ) {
   int value, default_value;
   int type;
   Highs_getOptionType( highs , highs_opt.data() , & type );
  switch( type ) {
    case( kHighsOptionTypeBool ): 
      Highs_getBoolOptionValues( highs , highs_opt.data() ,
                                   & value, & default_value);
      break;
    case( kHighsOptionTypeInt ):
      Highs_getIntOptionValues( highs , highs_opt.data() , & value, NULL ,
                                NULL , & default_value);
      break;
    default:
      throw( std::logic_error(
                 "HiGHSMILPSolver::get_dflt_int_par: "
                 "Option type not int or bool" ) );
   }
   return( default_value );
  }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double HiGHSMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( Inf< double >() );
  case( dblLwCutOff ): return( - Inf< double >() );
  }

 std::string highs_opt = highs_dbl_par_map( par );
 if( highs_opt.size() > 0 ) {
  if( highs_opt == "NoPar" )
    return( 0 );
  {
    double value, default_value;
    Highs_getDoubleOptionValues( highs , highs_opt.data() , & value, NULL ,
                              NULL , & default_value);
    return( default_value );
   }
 }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & HiGHSMILPSolver::get_dflt_str_par( idx_type par ) const
{
 // the defaults are read the first time they are asked for, under a lock
 // so that Solver in different threads can ask for them together
 static std::mutex mutex;
 std::lock_guard< std::mutex > lock( mutex );
 std::string value;
 static std::vector< std::string > default_value( strLastAlgParHiGHS -
					  strFirstHiGHSPar );

 if( ( par >= strFirstHiGHSPar ) && ( par < strLastAlgParHiGHS ) ) {
  auto i = par - strFirstHiGHSPar;
  
  if( default_value[ i ].empty() ) {
    std::string str_option = SMSpp_to_HiGHS_str_pars[ i ];

    value.assign( 512 , '\0' );
    default_value[ i ].assign( 512 , '\0' );

    // List some of the default value for HiGHS options. 
    // NOTE: this should not be necessary, but currently
    // Highs_getStringOptionValues is not properly working.
    if( str_option == "presolve" )
      default_value[ i ] = "choose";
    else if( str_option == "solver" )
      default_value[ i ] = "choose";
    else if( str_option == "parallel" )
      default_value[ i ] = "choose";
    else if( str_option == "run_crossover" )
      default_value[ i ] = "on";
    else if( str_option == "ranging" )
      default_value[ i ] = "off";
    else
      Highs_getStringOptionValues( highs ,
                                   SMSpp_to_HiGHS_str_pars[ i ].data() ,
                                   value.data() , default_value[ i ].data() );
    default_value[ i ].resize( std::strlen( default_value[ i ].c_str() ) );
   }

  return( default_value[ i ] );
  }

 return( MILPRelaxationSolver::get_dflt_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< int > & HiGHSMILPSolver::get_dflt_vint_par( idx_type par )
 const
{
 static std::vector< int > _empty;
 if( par == vintCutSepCfgInd )
  return( _empty );

 return( MILPSolver::get_dflt_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< std::string > & HiGHSMILPSolver::get_dflt_vstr_par(
							idx_type par ) const
{
 static std::vector< std::string > _empty;
 if( par == vstrConfigDBFName )
  return( _empty );

 return( MILPSolver::get_dflt_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int HiGHSMILPSolver::get_int_par( idx_type par ) const
{
 // intCutSepPar is now handled by MILPSolver base

 std::string highs_opt = highs_int_par_map( par );
  if( highs_opt.size() > 0 ) {

   int value, default_value;
   int type;
   Highs_getOptionType( highs , highs_opt.data() , & type );
   switch( type ) {
    case( kHighsOptionTypeBool ): 
      Highs_getBoolOptionValue( highs , highs_opt.data() , & value );
      break;
    case( kHighsOptionTypeInt ):
      Highs_getIntOptionValue( highs , highs_opt.data() , & value );
      break;
    default:
      throw( std::logic_error(
                 "HiGHSMILPSolver::get_int_par: "
                 "Option type not int or bool" ) );
   }

   return( value );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double HiGHSMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( UpCutOff );
  case( dblLwCutOff ): return( LwCutOff );
  }

 std::string highs_opt = highs_dbl_par_map( par );
 if( highs_opt.size() > 0 ) {
  double value;
  Highs_getDoubleOptionValue( highs , highs_opt.data() , & value );
  return( value );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & HiGHSMILPSolver::get_str_par( idx_type par ) const
{
 static thread_local std::string value;

 if( ( par >= strFirstHiGHSPar ) && ( par < strLastAlgParHiGHS ) ) {
  std::string highs_opt = SMSpp_to_HiGHS_str_pars[ par - strFirstHiGHSPar ];
  value.assign( 512 , '\0' );
  Highs_getStringOptionValue( highs , highs_opt.data() , value.data() );
  value.resize( std::strlen( value.c_str() ) );
  return( value );
  }

 return( MILPRelaxationSolver::get_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::vector< int > & HiGHSMILPSolver::get_vint_par( idx_type par ) const
{
 if( par == vintCutSepCfgInd )
  return( CutSepCfgInd );

 return( MILPSolver::get_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::vector< std::string > & HiGHSMILPSolver::get_vstr_par(
                                                           idx_type par )
 const
{
 if( par == vstrConfigDBFName )
  return( ConfigDBFName );

 return( MILPSolver::get_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type HiGHSMILPSolver::int_par_str2idx(
					     const std::string & name ) const
{
 // intCutSepPar is now handled by MILPSolver::int_par_str2idx()

 /* In HiGHSMILPSolver::*_par_str2idx() methods we check with MILPSolver
    first */

 idx_type idx = MILPRelaxationSolver::int_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // HiGHS options
 std::string highs_opt = name;
 auto array_pos = std::find( SMSpp_to_HiGHS_int_pars.begin() ,
                        SMSpp_to_HiGHS_int_pars.end() ,
                        highs_opt );

 if( array_pos != SMSpp_to_HiGHS_int_pars.end() ) {
  int pos = std::distance( SMSpp_to_HiGHS_int_pars.begin(), array_pos );
  auto idx_par = HiGHS_to_SMSpp_int_pars[ pos ].second;
  return( idx_par );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & HiGHSMILPSolver::int_par_idx2str( idx_type idx ) const
{
 // intCutSepPar is now handled by MILPSolver::int_par_idx2str() (via the
 // fall-through at the end of this method)

 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;
 par_name.reserve( 512 );

 if( ( idx >= intFirstHiGHSPar ) && ( idx < intLastAlgParHiGHS ) ) {
  par_name = SMSpp_to_HiGHS_int_pars[ idx - intFirstHiGHSPar ];
  return( par_name );
  }

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type HiGHSMILPSolver::dbl_par_str2idx( const std::string & name )
 const
{
 /* In HiGHSMILPSolver::*_par_str2idx() methods we check with MILPSolver
    first */

 idx_type idx = MILPRelaxationSolver::dbl_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // HiGHS options
 std::string highs_opt = name;
 auto array_pos = std::find( SMSpp_to_HiGHS_dbl_pars.begin() ,
                        SMSpp_to_HiGHS_dbl_pars.end() ,
                        highs_opt );

 if( array_pos != SMSpp_to_HiGHS_dbl_pars.end() ) {
  int pos = std::distance( SMSpp_to_HiGHS_dbl_pars.begin(), array_pos );
  auto idx_par = HiGHS_to_SMSpp_dbl_pars[ pos ].second;
  return( idx_par );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & HiGHSMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;
 par_name.reserve( 512 );

 if( ( idx >= dblFirstHiGHSPar ) && ( idx < dblLastAlgParHiGHS ) ) {
  par_name = SMSpp_to_HiGHS_dbl_pars[ idx - dblFirstHiGHSPar ];
  return( par_name );
  }

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type HiGHSMILPSolver::str_par_str2idx( const std::string & name )
 const
{
 /* In HiGHSMILPSolver::*_par_str2idx() methods we check with MILPSolver
    first */

 idx_type idx = MILPRelaxationSolver::str_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // HiGHS options
 std::string highs_opt = name;
 auto array_pos = std::find( SMSpp_to_HiGHS_str_pars.begin() ,
                        SMSpp_to_HiGHS_str_pars.end() ,
                        highs_opt);

 if( array_pos != SMSpp_to_HiGHS_str_pars.end() ) {
  int pos = std::distance( SMSpp_to_HiGHS_str_pars.begin(), array_pos );
  auto idx_par = HiGHS_to_SMSpp_str_pars[ pos ].second;
  return( idx_par );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & HiGHSMILPSolver::str_par_idx2str( idx_type idx ) const
{
 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;
 par_name.reserve( 512 );

 if( ( idx >= strFirstHiGHSPar ) && ( idx < strLastAlgParHiGHS ) ) {
  par_name = SMSpp_to_HiGHS_str_pars[ idx - strFirstHiGHSPar ];
  return( par_name );
  }

 return( MILPRelaxationSolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type HiGHSMILPSolver::vint_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vintCutSepCfgInd" )
  return( vintCutSepCfgInd );

 return( MILPSolver::vint_par_str2idx( name ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & HiGHSMILPSolver::vint_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vintCutSepCfgInd";
 if( idx == vintCutSepCfgInd )
  return( _pars );

 return( MILPSolver::vint_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type HiGHSMILPSolver::vstr_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vstrConfigDBFName" )
  return( vstrConfigDBFName );

 return( MILPSolver::vstr_par_str2idx( name ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & HiGHSMILPSolver::vstr_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vstrConfigDBFName";
 if( idx == vstrConfigDBFName )
  return( _pars );

 return( MILPSolver::vstr_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

#ifdef MILPSolver_DEBUG

void HiGHSMILPSolver::check_status( void )
{
 int nvars;
 nvars = Highs_getNumCol( highs );
 if( numcols != nvars )
  DEBUG_LOG( "numcols is " << numcols << " but Highs_getNumCol returns "
	     << nvars << std::endl );

 int nconstr;
 nconstr = Highs_getNumRow( highs );
 if( numrows != nconstr )
  DEBUG_LOG( "numrows is " << numrows << " but Highs_getNumRow returns "
	     << nconstr << std::endl );

 int nint = 0;
 for( int i = 0 ; i < numcols ; ++i ) {
  int type;
  Highs_getColIntegrality( highs , i , & type );
  if( type == kHighsVarTypeInteger )
   ++nint;
 }

 if( int_vars != nint )
  DEBUG_LOG( "int_vars is " << int_vars << " but HiGHS has actually "
	     << nint << " integer variables" << std::endl );

 MILPSolver::check_status();
 }

#endif

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE METHODS OF THE CLASS ------------------------*/
/*----------------------------------------------------------------------------

void HiGHSMILPSolver::reload_constraint( const LinearFunction * lf )
{
 // note: this is called in response to a FunctionMod, which means that
 // while the coefficients of the LinearFunction change, their number do
 // not; hence the set of nonzeros does not change. thus, IF WE WERE SURE
 // THAT NO Variable HAVE BEEN REMOVED TO THE CONSTRAINT, this would be
 // simple because we would just have to look at the Variable that are
 // currently active. unfortunately, this is not true because Modification
 // are managed asynchronously with the model changes, and therefore it is
 // possible that some Variable that are in the Constraint for HiGHSMILPSolver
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
 auto row = index_of_constraint( static_cast< const FRowConstraint * >(
						      lf->get_Observer() ) );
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

void HiGHSMILPSolver::reload_objective( Function * f )
{
 // note: this is called in response to a FunctionMod, which means that
 // while the coefficients of the LinearFunction change, their number do
 // not; hence the set of nonzeros does not change. thus, IF WE WERE SURE
 // THAT NO Variable HAVE BEEN REMOVED TO THE CONSTRAINT, this would be
 // simple because we would just have to look at the Variable that are
 // currently active. unfortunately, this is not true because Modification
 // are managed asynchronously with the model changes, and therefore it is
 // possible that some Variable that are in the Objective for HiGHSMILPSolver
 // (have a nonzero coefficient) may no longer be in the LinearFunction.
 // this may lead to some coefficients to mistakenly remain nonzero after
 // the call
 //
 // however, if this is the case then there is a Modification in the queue
 // following the one that caused this call where the Variable are removed
 // from the LinearFunction. during the management of that Modification the
 // erroneous nonzero coefficients will be zeroed

 const double w = objective_weight( f );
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
    values.push_back( w * el.second );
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
    values.push_back( w * std::get< 1 >( el ) );
    // quadratic coefficients need be changed one at a time
    CPXchgqpcoef( env , lp , idx , idx , 2 * w * std::get< 2 >( el ) );
    }

  CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );
  
  update_problem_type( true );
  return;
  }

 // this should never happen
 throw( std::invalid_argument( "Unknown type of Objective Function" ) );

 }  // end( HiGHSMILPSolver::reload_objective )

----------------------------------------------------------------------------*/
/*
void HiGHSMILPSolver::update_problem_type( bool quad )
{
 // (preserved skeleton from the CPLEX backend; kept here for reference
 // while the HiGHS equivalent is not needed)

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
   default: throw( std::runtime_error( "Wrong CPLEX problem type" ) );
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
  default: throw( std::runtime_error( "Wrong CPLEX problem type" ) );
  }
 }*/

/*--------------------------------------------------------------------------*/

Configuration * HiGHSMILPSolver::get_cfg( Index ci ) const
{
 if( ci >= CutSepCfgInd.size() )
  return( nullptr );
 auto dbi = CutSepCfgInd[ ci ];
 if( ( dbi < 0 ) || ( Index( dbi ) >= v_ConfigDB.size() ) )
  return( nullptr );
 return( v_ConfigDB[ dbi ] );
 }

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::generate_qobj_hessian( void )
{
 q_hessian.assign( numcols , {} );
 q_hessian_nnz = 0;

 // the diagonal first, so that each column is born ordered, then the terms
 // x_i x_j, i != j, that MILPSolver keeps in the three parallel vectors
 for( int j = 0 ; j < numcols ; ++j )
  if( q_objective[ j ] != 0 ) {
   q_hessian[ j ].emplace_back( j , 2 * q_objective[ j ] );
   ++q_hessian_nnz;
   }

 for( Index k = 0 ; k < ndq_objective.size() ; ++k )
  add_to_hessian( ndq_rowind[ k ] , ndq_colind[ k ] , ndq_objective[ k ] );

 f_hessian_changed = true;

 }  // end( HiGHSMILPSolver::generate_qobj_hessian )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::add_to_hessian( int i , int j , double delta )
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
  // a sum that brings the entry back to 0 up to the rounding is 0: a
  // residue on a singular Hessian is enough to make it not convex
  const double old = it->second;
  it->second += delta;
  const double eps = 64 * std::numeric_limits< double >::epsilon();
  if( std::abs( it->second ) <=
      eps * std::max( std::abs( old ) , std::abs( delta ) ) )
   it->second = 0;
  if( it->second == 0 ) {  // the term is gone
   col.erase( it );
   --q_hessian_nnz;
   }
  }
 else {
  col.emplace( it , i , delta );
  ++q_hessian_nnz;
  }

 f_hessian_changed = true;

 }  // end( HiGHSMILPSolver::add_to_hessian )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::set_hessian( int i , int j , double value )
{
 if( i < j )
  std::swap( i , j );

 auto & col = q_hessian[ j ];
 auto it = std::lower_bound( col.begin() , col.end() , i ,
                             []( const auto & e , int r ) {
                              return( e.first < r );
                              } );

 if( ( it != col.end() ) && ( it->first == i ) ) {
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

 f_hessian_changed = true;

 }  // end( HiGHSMILPSolver::set_hessian )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::remove_hessian_columns(
                                     const std::vector< HighsInt > & del )
{
 if( del.empty() )
  return;

 const bool had = ( q_hessian_nnz > 0 );

 // the terms of the columns go with them
 for( auto c : del )
  if( c < HighsInt( q_hessian.size() ) )
   q_hessian_nnz -= int( q_hessian[ c ].size() );
 erase_sorted( q_hessian , del );

 if( q_hessian_nnz == 0 ) {  // nothing to renumber
  if( had )  // HiGHS keeps a Hessian with no nonzero, and takes it for a QP
   f_hessian_changed = true;
  return;
  }

 // the terms of the rows are found in the columns before them, and every
 // other index moves down by as many columns of del as come before it
 for( auto & col : q_hessian ) {
  if( col.empty() || ( col.back().first < del.front() ) )
   continue;
  auto w = std::lower_bound( col.begin() , col.end() , del.front() ,
                             []( const auto & e , HighsInt r ) {
                              return( e.first < r );
                              } );
  for( auto r = w ; r != col.end() ; ++r ) {
   const auto b = below( del , r->first );
   if( ( b < HighsInt( del.size() ) ) && ( del[ b ] == r->first ) ) {
    --q_hessian_nnz;
    continue;
    }
   *w = *r;
   w->first -= b;
   ++w;
   }
  col.erase( w , col.end() );
  }

 if( had && ( q_hessian_nnz == 0 ) )  // [see above]
  f_hessian_changed = true;

 }  // end( HiGHSMILPSolver::remove_hessian_columns )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::pass_hessian( const char * caller )
{
 if( ! f_hessian_changed )
  return;

 f_hessian_changed = false;

 // HiGHS wants the lower triangle column by column, which is what q_hessian
 // is: only the starts have to be counted
 std::vector< HighsInt > start( numcols + 1 , 0 );
 std::vector< HighsInt > index;
 std::vector< double > value;
 index.reserve( q_hessian_nnz );
 value.reserve( q_hessian_nnz );

 for( int j = 0 ; j < numcols ; ++j ) {
  start[ j ] = HighsInt( index.size() );
  if( j < int( q_hessian.size() ) )
   for( const auto & e : q_hessian[ j ] ) {
    index.push_back( e.first );
    value.push_back( e.second );
    }
  }

 const auto status = Highs_passHessian( highs , numcols , index.size() ,
                                        kHighsHessianFormatTriangular ,
                                        start.data() , index.data() ,
                                        value.data() );

 if( status == kHighsStatusError )
  throw( std::runtime_error( std::string( "HiGHSMILPSolver::" ) + caller +
                             ": Highs_passHessian returned with kHighsStatus "
                             + std::to_string( status ) ) );

 }  // end( HiGHSMILPSolver::pass_hessian )

/*--------------------------------------------------------------------------*/

void HiGHSMILPSolver::change_obj_costs( std::vector< int > & idx ,
                                        std::vector< double > & val ,
                                        bool add , bool removal )
{
 if( idx.empty() )
  return;

 // HiGHS wants the set ordered and without repetitions: a column named more
 // than once takes the sum of its deltas if they are added to the old cost,
 // and the last value otherwise
 std::vector< Index > perm( idx.size() );
 std::iota( perm.begin() , perm.end() , 0 );
 std::stable_sort( perm.begin() , perm.end() ,
                   [ & idx ]( Index a , Index b ) {
                    return( idx[ a ] < idx[ b ] );
                    } );

 std::vector< HighsInt > set;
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

 if( add )  // the old costs are those HiGHS has [see col_cost]
  for( Index k = 0 ; k < set.size() ; ++k ) {
   const double old = col_cost[ set[ k ] ];
   const double change = nval[ k ];
   double newval = old + change;
   if( removal ) {
    const double scale = std::max( { 1.0 , std::abs( old ) ,
                                    std::abs( change ) } );
    if( std::isfinite( newval ) &&
        ( std::abs( newval ) <= obj_removal_tol * scale ) )
     newval = 0.0;
    }
   nval[ k ] = newval;
   }

 Highs_changeColsCostBySet( highs , set.size() , set.data() , nval.data() );
 for( Index k = 0 ; k < set.size() ; ++k )
  col_cost[ set[ k ] ] = nval[ k ];

 }  // end( HiGHSMILPSolver::change_obj_costs )

/*--------------------------------------------------------------------------*/
/*--------------------- End File HiGHSMILPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
