/*--------------------------------------------------------------------------*/
/*------------------------- File DAQPMILPSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the DAQPMILPSolver class, which implements the
 * MILPSolver interface for convex Quadratic Programs with linear
 * constraints using the dual active-set solver DAQP.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include <Eigen/Dense>

#include "DAQPMILPSolver.h"

#include <daqp/utils.h>

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static const std::array< std::string , 3 > DAQP_int_pars_str = {
 "intDAQPWarmStart" , "intDAQPEqReduction" , "intDAQPCycleTol" };

static const std::array< std::string , 5 > DAQP_dbl_pars_str = {
 "dblDAQPDualTol" , "dblDAQPZeroTol" , "dblDAQPPivotTol" ,
 "dblDAQPEpsProx" , "dblDAQPEtaProx" };

// an eigenvalue of H up to this times the largest one is 0 [see descent_ray()]
static constexpr double DAQP_KER_TOL = 1e-9;

/*--------------------------------------------------------------------------*/
/*------------------------- FACTORY MANAGEMENT -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( DAQPMILPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

DAQPMILPSolver::DAQPMILPSolver( void ) : MILPRelaxationSolver()
{
 daqp_default_settings( & d_settings );
 }

/*--------------------------------------------------------------------------*/

DAQPMILPSolver::~DAQPMILPSolver()
{
 free_workspace();
 }

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( what );
 if( d_keep_work )  // load_problem() gives the new problem to the workspace
  return;
 free_workspace();
 d_ws.clear();
 d_ws_n = -1;
 d_n = d_m = 0;
 d_loaded = false;
 d_exitflag = 0;
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::load_problem( void )
{
 // the workspace points to d_dq, which the load of MILPSolver leaves as it
 // is: it is kept, so that the new problem can be given to it
 d_keep_work = true;
 try {
  MILPSolver::load_problem();
  }
 catch( ... ) {
  d_keep_work = false;
  free_workspace();
  throw;
  }
 d_keep_work = false;

 if( numquadrows > 0 ) {
  free_workspace();
  refuse( quad_rows_refusal() );
  }

 if( ( int_vars > 0 ) && ( relax_int_vars == 0 ) ) {
  free_workspace();
  refuse( "DAQPMILPSolver::load_problem: integer "
	  "variables are only supported if relaxed "
	  "(intRelaxIntVars)" );
  }

 DenseQP qp;
 make_dense_qp( qp , ( objsense == -1 ) ? -1 : 1 , DAQP_INF );
 f_changed = 0;
 if( reuse_workspace( qp , true ) )
  return;

 // the working set of the previous problem, moved to the columns and rows
 // that are still there [see previous_column_index()], the new ones
 // inactive, so that a solve after columns or rows have been added or
 // removed starts from the previous one as well; it is kept on all the
 // columns and rows of MILPSolver, those that DAQP is not given included
 free_workspace();
 if( d_ws_n >= 0 ) {
  const auto [ pn , pm ] = previous_sizes();
  if( ( d_ws_n == pn ) && ( d_ws.size() == std::size_t( pn + pm ) ) ) {
   std::vector< int > ws( numcols + numrows , 0 );
   for( int j = 0 ; j < numcols ; ++j )
    if( const int pj = previous_column_index( j ) ; pj >= 0 )
     ws[ j ] = d_ws[ pj ];
   for( int i = 0 ; i < numrows ; ++i )
    if( const int pi = previous_row_index( i ) ; pi >= 0 )
     ws[ numcols + i ] = d_ws[ pn + pi ];
   d_ws = std::move( ws );
   d_ws_n = numcols;
   }
  else {
   d_ws.clear();
   d_ws_n = -1;
   }
  }

 d_dq = std::move( qp );
 use_data();

 }  // end( DAQPMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::use_data( void )
{
 d_sign = d_dq.sign;  // DAQP minimizes
 const int n = d_n = d_dq.n;
 d_m = n + d_dq.m;

 make_sides();

 d_x.assign( n , 0 );
 d_lam.assign( d_m , 0 );
 d_loaded = true;
 d_exitflag = 0;
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::make_sides( void )
{
 // the sides: the bounds first, then the rows; a fixed variable and an
 // equality row are constraints that DAQP keeps active
 d_bl.resize( d_m );
 d_bu.resize( d_m );
 std::copy( d_dq.lb.begin() , d_dq.lb.end() , d_bl.begin() );
 std::copy( d_dq.rl.begin() , d_dq.rl.end() , d_bl.begin() + d_n );
 std::copy( d_dq.ub.begin() , d_dq.ub.end() , d_bu.begin() );
 std::copy( d_dq.ru.begin() , d_dq.ru.end() , d_bu.begin() + d_n );
 d_fixed.assign( d_m , 0 );
 for( int i = 0 ; i < d_m ; ++i )
  if( d_bl[ i ] == d_bu[ i ] )
   d_fixed[ i ] = DAQP_ACTIVE | DAQP_IMMUTABLE;
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::update_data( void )
{
 // the columns or the rows of the QP change: it is made again, and given
 // to the workspace if it can be, else DAQP is set up again from the
 // working set on the old ones
 if( ! refresh_dense_qp( d_dq ) ) {
  DenseQP qp;
  make_dense_qp( qp , ( objsense == -1 ) ? -1 : 1 , DAQP_INF );
  if( ! reuse_workspace( qp , false ) ) {
   free_workspace();
   d_dq = std::move( qp );
   use_data();
   }
  return;
  }

 // the same QP with new vectors, written where d_qp points to; the
 // workspace keeps its factorization and its working set, unless the
 // constraints that the problem fixes are not the same
 const auto fixed = d_fixed;
 make_sides();
 if( ( fixed != d_fixed ) || ( ! d_has_work ) )
  d_loaded = true;
 if( d_loaded )
  return;

 if( timed( ePhaseSetup , [ this ] {
	    return( daqp_update_ldp( DAQP_UPDATE_v | DAQP_UPDATE_d , & d_work ,
				     & d_qp ) ); } ) < 0 )
  d_loaded = true;
 else
  ++d_counts.updates;
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::permute_rows( DenseQP & qp ,
				   const std::vector< int > & order )
{
 const int n = qp.n;
 const int m = order.size();
 std::vector< int > row( m );
 std::vector< double > A( std::size_t( m ) * n ) , rl( m ) , ru( m );
 for( int t = 0 ; t < m ; ++t ) {
  const int s = order[ t ];
  row[ t ] = qp.row[ s ];
  qp.rpos[ row[ t ] ] = t;
  rl[ t ] = qp.rl[ s ];
  ru[ t ] = qp.ru[ s ];
  std::copy_n( qp.A.begin() + std::size_t( s ) * n , n ,
	       A.begin() + std::size_t( t ) * n );
  }
 qp.row = std::move( row );
 qp.A = std::move( A );
 qp.rl = std::move( rl );
 qp.ru = std::move( ru );
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::reuse_workspace( DenseQP & qp , bool reloaded )
{
 if( ( ! d_has_work ) || d_loaded || ( ! d_warm_start ) ||
     ( qp.sign != d_dq.sign ) || ( qp.n != d_dq.n ) ||
     ( d_work.n != d_n ) || ( d_work.ms != d_n ) || ( d_work.m != d_m ) )
  return( false );
 #ifdef DAQP_IS_REDUCED
  // the workspace holds, or may form, the LDP of a reduced problem
  if( DAQP_IS_REDUCED( & d_work ) ||
      ( d_settings.eq_reduction == DAQP_EQ_REDUCTION_ON ) )
   return( false );
 #endif

 const int n = d_n;
 for( int k = 0 ; k < n ; ++k )
  if( ( reloaded ? previous_column_index( qp.col[ k ] ) : qp.col[ k ] ) !=
      d_dq.col[ k ] )
   return( false );
 if( qp.H != d_dq.H )
  return( false );

 // what the reuse does not carry over, in the versions of DAQP that have
 // it: the weights of the soft constraints, an implicit M, a branch and
 // bound, an AVI, which are set up from scratch
 const bool plain = []( const auto & w ) {
  bool ok = true;
  if constexpr( requires { w.rho_ls; } )
   ok = ok && ( w.rho_ls == nullptr );
  if constexpr( requires { w.Mop; } )
   ok = ok && ( w.Mop == nullptr );
  if constexpr( requires { w.bnb; } )
   ok = ok && ( w.bnb == nullptr );
  if constexpr( requires { w.avi; } )
   ok = ok && ( w.avi == nullptr );
  return( ok );
  }( d_work );
 if( ! plain ) {
  ++d_counts.unsupported;
  return( false );
  }

 // the row of d_dq of each row of qp, if any: those of d_dq that are still
 // there come first, in their order, then the new ones
 const int om = d_dq.m;
 const int nm = qp.m;
 const int onr = d_dq.rpos.size();
 std::vector< int > here( om , -1 );  // the row of qp of each one of d_dq
 std::vector< char > old( nm , 0 );
 for( int s = 0 ; s < nm ; ++s ) {
  const int i = reloaded ? previous_row_index( qp.row[ s ] ) : qp.row[ s ];
  const int r = ( ( i >= 0 ) && ( i < onr ) ) ? d_dq.rpos[ i ] : -1;
  if( ( r >= 0 ) && ( here[ r ] < 0 ) ) {
   here[ r ] = s;
   old[ s ] = 1;
   }
  }
 std::vector< int > order;
 std::vector< int > from;  // the row of d_dq of each row, or -1
 order.reserve( nm );
 from.reserve( nm );
 for( int r = 0 ; r < om ; ++r )
  if( here[ r ] >= 0 ) {
   order.push_back( here[ r ] );
   from.push_back( r );
   }
 for( int s = 0 ; s < nm ; ++s )
  if( ! old[ s ] ) {
   order.push_back( s );
   from.push_back( -1 );
   }
 bool sorted = true;
 for( int t = 0 ; t < nm ; ++t )
  if( order[ t ] != t ) {
   sorted = false;
   break;
   }
 if( ! sorted )
  permute_rows( qp , order );

 // the factorization of the working set is kept unless a constraint of it
 // leaves, changes or stops being fixed, or one becomes fixed; a row out
 // of it whose coefficients change is transformed again
 const int m = n + nm;
 auto oldc = [ & ]( int t ) {  // the constraint of d_dq of each one, or -1
  return( t < n ? t : ( from[ t - n ] >= 0 ? n + from[ t - n ] : -1 ) );
  };
 auto fixed = [ & ]( int t ) {
  const bool eq = ( t < n ) ? ( qp.lb[ t ] == qp.ub[ t ] )
                            : ( qp.rl[ t - n ] == qp.ru[ t - n ] );
  return( eq ? ( DAQP_ACTIVE | DAQP_IMMUTABLE ) : 0 );
  };
 bool keep = true;
 for( int r = 0 ; r < om ; ++r )
  if( ( here[ r ] < 0 ) && ( d_work.sense[ n + r ] & DAQP_ACTIVE ) )
   keep = false;
 std::vector< int > fresh;  // the rows to be transformed
 for( int t = 0 ; t < m ; ++t ) {
  const int o = oldc( t );
  if( o < 0 ) {
   if( fixed( t ) )
    keep = false;
   fresh.push_back( t - n );
   continue;
   }
  if( fixed( t ) != d_fixed[ o ] )
   keep = false;
  if( ( t >= n ) &&
      ( ! std::equal( qp.A.begin() + std::size_t( t - n ) * n ,
		      qp.A.begin() + std::size_t( t - n + 1 ) * n ,
		      d_dq.A.begin() + std::size_t( o - n ) * n ) ) ) {
   if( d_work.sense[ o ] & DAQP_ACTIVE )
    keep = false;
   fresh.push_back( t - n );
   }
  }
 std::vector< int > to( d_m , -1 );  // the new index of each constraint
 for( int t = 0 ; t < m ; ++t )
  if( const int o = oldc( t ) ; o >= 0 )
   to[ o ] = t;
 for( int j = 0 ; keep && ( j < d_work.n_active ) ; ++j )
  if( to[ d_work.WS[ j ] ] < 0 )
   keep = false;

 // the data of the workspace on the new constraints, out of the old ones;
 // the rows to be transformed are left for later, and if the working set
 // is factorized again all of them are
 auto alloc = []( std::size_t k , std::size_t size ) {
  return( std::malloc( std::max( k , std::size_t( 1 ) ) * size ) );
  };
 auto M = static_cast< c_float * >( alloc( std::size_t( nm ) * n ,
                                           sizeof( c_float ) ) );
 auto scaling = static_cast< c_float * >( alloc( m , sizeof( c_float ) ) );
 auto dupper = static_cast< c_float * >( alloc( m , sizeof( c_float ) ) );
 auto dlower = static_cast< c_float * >( alloc( m , sizeof( c_float ) ) );
 auto sense = static_cast< int * >( alloc( m , sizeof( int ) ) );
 if( ( ! M ) || ( ! scaling ) || ( ! dupper ) || ( ! dlower ) ||
     ( ! sense ) ) {
  std::free( M );
  std::free( scaling );
  std::free( dupper );
  std::free( dlower );
  std::free( sense );
  return( false );
  }
 for( int t = 0 ; t < m ; ++t ) {
  const int o = oldc( t );
  scaling[ t ] = ( o >= 0 ) ? d_work.scaling[ o ] : 1;
  sense[ t ] = ( o >= 0 ) ? d_work.sense[ o ] : fixed( t );
  if( ( t >= n ) && ( o >= 0 ) )
   std::copy_n( d_work.M + std::size_t( o - n ) * n , n ,
		M + std::size_t( t - n ) * n );
  }

 if( keep && ( ! fresh.empty() ) ) {
  // the rows to be transformed, by DAQP on a view of the workspace that
  // has them alone, together with the bounds, whose scaling it reads
  const int k = fresh.size();
  std::vector< c_float > A( std::size_t( k ) * n ) , Mk( A.size() );
  std::vector< c_float > sc( n + k ) , bu( n + k ) , bl( n + k );
  std::vector< int > sn( n + k );
  std::copy_n( d_work.scaling , n , sc.begin() );
  for( int h = 0 ; h < k ; ++h ) {
   const int r = fresh[ h ];
   std::copy_n( qp.A.begin() + std::size_t( r ) * n , n ,
		A.begin() + std::size_t( h ) * n );
   bu[ n + h ] = qp.ru[ r ];
   bl[ n + h ] = qp.rl[ r ];
   sn[ n + h ] = fixed( n + r );
   }
  DAQPProblem vqp = d_qp;
  vqp.bupper = bu.data();
  vqp.blower = bl.data();
  DAQPWorkspace view = d_work;
  view.qp = & vqp;
  view.m = n + k;
  view.M = Mk.data();
  view.scaling = sc.data();
  view.sense = sn.data();
  if( timed( ePhaseSetup , [ & ] {
	     return( daqp_update_M( & view , A.data() ) ); } ) < 0 )
   keep = false;
  else
   for( int h = 0 ; h < k ; ++h ) {
    const int r = fresh[ h ];
    std::copy_n( Mk.begin() + std::size_t( h ) * n , n ,
		 M + std::size_t( r ) * n );
    scaling[ n + r ] = sc[ n + h ];
    sense[ n + r ] = sn[ n + h ];
    }
  }

 // the working set, on the new indices of its constraints
 if( keep )
  for( int j = 0 ; j < d_work.n_active ; ++j )
   d_work.WS[ j ] = to[ d_work.WS[ j ] ];

 std::free( d_work.M );
 std::free( d_work.scaling );
 std::free( d_work.dupper );
 std::free( d_work.dlower );
 std::free( d_work.sense );
 d_work.M = M;
 d_work.scaling = scaling;
 d_work.dupper = dupper;
 d_work.dlower = dlower;
 d_work.sense = sense;
 [ nm ]( auto & w ) {  // the scratch of the newer versions of DAQP
  if constexpr( requires { w.Mu; } ) {
   std::free( w.Mu );
   w.Mu = ( nm > 0 ) ? static_cast< c_float * >(
                        std::malloc( std::size_t( nm ) * sizeof( c_float ) ) )
                     : nullptr;
   }
  }( d_work );

 // the new problem, whose constraints are those of the workspace
 d_dq = std::move( qp );
 d_m = m;
 make_sides();
 d_lam.assign( d_m , 0 );
 d_exitflag = 0;

 // the working set of a new setup: the constraints the problem fixes and
 // those of the last working set that it does not fix, unless fixed before
 d_sense.assign( sense , sense + m );
 if( ! keep )
  for( int t = 0 ; t < m ; ++t ) {
   const int o = oldc( t );
   const int ws = ( o >= 0 ) ? sense[ t ] : 0;
   d_sense[ t ] = d_fixed[ t ];
   if( ( ! d_fixed[ t ] ) && ( ! ( ws & DAQP_IMMUTABLE ) ) )
    d_sense[ t ] |= ws & ( DAQP_ACTIVE | DAQP_LOWER );
   }

 d_qp.m = m;
 d_qp.H = d_dq.H.data();
 d_qp.f = d_dq.f.data();
 d_qp.A = d_dq.A.empty() ? nullptr : d_dq.A.data();
 d_qp.bupper = d_bu.data();
 d_qp.blower = d_bl.data();
 d_qp.sense = d_sense.data();

 // the sizes of the arrays just given, whatever daqp_update_ldp() does
 d_work.m = m;
 const int mask = keep ? ( DAQP_UPDATE_v | DAQP_UPDATE_d ) :
  ( DAQP_UPDATE_M | DAQP_UPDATE_v | DAQP_UPDATE_d | DAQP_UPDATE_sense );
 if( timed( ePhaseSetup , [ & ] {
	    return( daqp_update_ldp( mask , & d_work , & d_qp ) ); } ) < 0 )
  d_loaded = true;  // set up from scratch at the next solve
 else
  ++( keep ? d_counts.kept : d_counts.refactor );

 return( true );

 }  // end( DAQPMILPSolver::reuse_workspace )

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE MODEL -----------------------*/
/*--------------------------------------------------------------------------*/

int DAQPMILPSolver::guts_of_compute( void )
{
 const long iter0 = elapsed_iter;

 // the data changed in place since the last solve [see updates_in_place()]
 if( f_changed ) {
  update_data();
  f_changed = 0;
  }

 // a bound whose lower side is above the upper one makes the problem
 // infeasible, and so would a row, were it not an equality already [see
 // MILPSolver::track_inverted_row()]: DAQP sees it in a solve from scratch,
 // but a solve from the working set of the previous one after
 // daqp_update_ldp() may end optimal at a point violating one of the sides
 for( int i = 0 ; i < d_n ; ++i )
  if( d_bl[ i ] > d_bu[ i ] ) {
   d_exitflag = DAQP_EXIT_INFEASIBLE;
   return( sol_status = decode_exitflag( d_exitflag ) );
   }

 // a solve started from the working set of the previous one may end
 // unbounded or infeasible on a problem that a solve from scratch finds
 // optimal (DAQP 0.11 after one iteration, on a master problem of a
 // cutting-plane method whose components start empty): one more try with
 // no working set; likewise a solve that DAQP gives up as cycling, which
 // with a singular H it may do on a problem it then solves when allowed
 // more cycles (an SVM dual with more samples than features), is repeated
 // from scratch with 10 and then 100 times as many
 const int cycle_tol = d_settings.cycle_tol;
 int retry = 0;

 // with a singular H, a solve from scratch may also end unbounded on a
 // problem with an optimum (DAQP 0.11 and 0.12): DAQP takes a step along
 // the last proximal step d as one with no curvature if d'Hd <= zero_tol
 // max_j |H_jj| d'd, and the components of d along the zero diagonal of H,
 // stopped by constraints already active, may make d'd large enough for
 // this to hold while the others have curvature (the primal master problem
 // of a bundle method with t small, whose H is 1/t on the directions and 0
 // on the values of the components): the solve is repeated from scratch
 // once with zero_tol / max_j |H_jj|, with which a direction with no
 // curvature at all still has none
 const double zero_tol = d_settings.zero_tol;
 double hmax = 0;
 for( int i = 0 ; i < d_n ; ++i )
  hmax = std::max( hmax ,
		   std::abs( d_dq.H[ std::size_t( i ) * d_n + i ] ) );
 bool tol_retry = false;
 for( bool cold = false ; ; cold = true ) {
  bool warm = false;  // true if the solve starts from a working set
  if( d_loaded || ( ! d_has_work ) || cold ) {
   free_workspace();

   // the constraints the problem fixes, and the working set of the
   // previous solve on the others, if any and of the same size; a
   // constraint that the previous problem fixed and this one does not is
   // left out, since it was active for being fixed rather than at the
   // solution
   d_sense = d_fixed;
   if( d_warm_start && ( ! cold ) && ( d_ws_n == numcols ) &&
       ( d_ws.size() == std::size_t( numcols + numrows ) ) )
    for( int i = 0 ; i < d_m ; ++i ) {
     const int ws = d_ws[ ( i < d_n ) ? d_dq.col[ i ]
                                      : numcols + d_dq.row[ i - d_n ] ];
     if( ( ! d_fixed[ i ] ) && ( ! ( ws & DAQP_IMMUTABLE ) ) ) {
      d_sense[ i ] |= ws & ( DAQP_ACTIVE | DAQP_LOWER );
      if( ws & DAQP_ACTIVE )
       warm = true;
      }
     }

   d_qp = DAQPProblem{};
   d_qp.n = d_n;
   d_qp.m = d_m;
   d_qp.ms = d_n;
   d_qp.H = d_dq.H.data();
   d_qp.f = d_dq.f.data();
   d_qp.A = d_dq.A.empty() ? nullptr : d_dq.A.data();
   d_qp.bupper = d_bu.data();
   d_qp.blower = d_bl.data();
   d_qp.sense = d_sense.data();

   d_work = DAQPWorkspace{};
   d_work.settings = & d_settings;
   double setup_time = 0;
   const int flag = timed( ePhaseSetup , [ & ] {
    return( setup_daqp( & d_qp , & d_work , & setup_time ) ); } );
   if( flag < 0 ) {
    d_work.settings = nullptr;
    free_daqp_workspace( & d_work );
    free_daqp_ldp( & d_work );
    d_exitflag = flag;
    d_loaded = false;
    d_settings.cycle_tol = cycle_tol;
    d_settings.zero_tol = zero_tol;
    return( sol_status = decode_exitflag( flag ) );
    }
   d_has_work = true;
   d_loaded = false;
   ++d_counts.setups;
   }
  else
   warm = true;  // the workspace keeps the working set of its last solve

  // DAQP keeps its own iteration limit if none is set, and has no time
  // limit if its own is 0, so that a time limit of 0 is the smallest
  // positive one; the solve has what is left of dblMaxTime, the limit of
  // the whole compute() [see MILPSolver::time_left()]
  d_settings.iter_limit = ( d_max_iter < Inf< int >() ) ?
   d_max_iter : DAQP_DEFAULT_ITER_LIMIT;
  d_settings.time_limit = ( d_max_time < Inf< double >() ) ?
   std::max( time_left( d_max_time ) ,
             std::numeric_limits< double >::min() ) : 0;

  d_res = DAQPResult{};
  d_res.x = d_x.data();
  d_res.lam = d_lam.data();
  timed( ePhaseSolve , [ this ] { daqp_solve( & d_res , & d_work ); } );
  d_exitflag = d_res.exitflag;
  elapsed_iter += d_res.iter;

  if( ( d_exitflag == DAQP_EXIT_CYCLE ) && ( retry++ < 2 ) ) {
   d_settings.cycle_tol = 10 * std::max( d_settings.cycle_tol , 1 );
   continue;
   }

  if( ( d_exitflag == DAQP_EXIT_UNBOUNDED ) && ( cold || ( ! warm ) ) &&
      ( ! tol_retry ) && ( hmax > 1 ) ) {
   tol_retry = true;
   d_settings.zero_tol = zero_tol / hmax;
   continue;
   }

  if( cold || ( ! warm ) || ( ( d_exitflag != DAQP_EXIT_UNBOUNDED ) &&
                              ( d_exitflag != DAQP_EXIT_INFEASIBLE ) ) )
   break;
  }
 d_settings.cycle_tol = cycle_tol;
 d_settings.zero_tol = zero_tol;

 // with a singular H (the proximal-point iterations) DAQP may take a problem
 // unbounded below for an infeasible one: the rows are feasible if the same
 // problem with no linear term has a solution, and a convex QP with a
 // feasible point and no optimum is unbounded below
 if( ( d_exitflag == DAQP_EXIT_INFEASIBLE ) && rows_feasible() )
  d_exitflag = DAQP_EXIT_UNBOUNDED;

 // nor does DAQP tell that a problem whose H is singular is unbounded below:
 // its proximal-point iterations drift along a direction of recession
 // until the iteration limit, or cycle [see descent_ray()]
 if( ( ( d_exitflag == DAQP_EXIT_ITERLIMIT ) ||
       ( d_exitflag == DAQP_EXIT_CYCLE ) ) && descent_ray() &&
     rows_feasible() )
  d_exitflag = DAQP_EXIT_UNBOUNDED;

 // the value is computed here rather than taken from DAQP, whose value of a
 // problem solved by proximal-point iterations (e.g., a Linear Program) is
 // not that of the problem
 d_fval = d_dq.fconst;
 if( solved() )
  for( int i = 0 ; i < d_n ; ++i ) {
   double Hx = 0;
   for( int j = 0 ; j < d_n ; ++j )
    Hx += d_dq.H[ std::size_t( i ) * d_n + j ] * d_x[ j ];
   d_fval += d_x[ i ] * ( d_dq.f[ i ] + Hx / 2 );
   }

 sol_status = decode_exitflag( d_exitflag );
 if( f_log && ( log_verbosity >= 1 ) ) {
  *f_log << "DAQPMILPSolver: status " << sol_status << ", iterations "
	 << elapsed_iter - iter0 << "; since the last solve, workspaces "
	 << "set up " << d_counts.setups - d_logged.setups
	 << ", reused keeping the factorization "
	 << d_counts.kept - d_logged.kept << ", factorizing it again "
	 << d_counts.refactor - d_logged.refactor << ", updated in place "
	 << d_counts.updates - d_logged.updates << ", not reusable "
	 << d_counts.unsupported - d_logged.unsupported << std::endl;
  d_logged = d_counts;
  }

 return( sol_status );

 }  // end( DAQPMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

int DAQPMILPSolver::decode_exitflag( int exitflag )
{
 switch( exitflag ) {
  case( DAQP_EXIT_OPTIMAL ):
 #ifdef DAQP_EXIT_OPTIMAL_INEXACT
  case( DAQP_EXIT_OPTIMAL_INEXACT ):
 #endif
  case( DAQP_EXIT_SOFT_OPTIMAL ):
   return( kOK );
  case( DAQP_EXIT_INFEASIBLE ): return( kInfeasible );
  case( DAQP_EXIT_UNBOUNDED ):  return( kUnbounded );
  case( DAQP_EXIT_ITERLIMIT ):  return( kStopIter );
  case( DAQP_EXIT_TIMELIMIT ):  return( kStopTime );
  default:                      return( kError );
  }
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::rows_feasible( void )
{
 // copies of all that DAQP is given, which its setup may change in place
 std::vector< double > f0( d_n , 0 );
 std::vector< double > H( d_dq.H ) , A( d_dq.A ) , bu( d_bu ) , bl( d_bl );
 std::vector< int > sense( d_fixed );
 DAQPProblem qp = d_qp;
 qp.H = H.data();
 qp.f = f0.data();
 qp.A = A.empty() ? nullptr : A.data();
 qp.bupper = bu.data();
 qp.blower = bl.data();
 qp.sense = sense.data();
 DAQPSettings settings = d_settings;

 // daqp_quadprog() sets the problem up, solves it and frees what it made
 std::vector< double > x( d_n , 0 );
 std::vector< double > lam( d_m , 0 );
 DAQPResult res{};
 res.x = x.data();
 res.lam = lam.data();
 timed( ePhaseSolve , [ & ] { daqp_quadprog( &res , &qp , &settings ); } );
 elapsed_iter += res.iter;
 const bool feasible = ( decode_exitflag( res.exitflag ) == kOK );
 return( feasible );
 }

/*--------------------------------------------------------------------------*/

State * DAQPMILPSolver::get_State( void ) const
{
 auto st = new MILPSolverState();
 st->solver = classname();
 if( d_has_work ) {  // as free_workspace() takes it
  const int nc = d_dq.pos.size();
  st->col_stat.assign( nc + d_dq.rpos.size() , 0 );
  for( int k = 0 ; k < d_work.m ; ++k )
   st->col_stat[ ( k < d_work.n ) ? d_dq.col[ k ]
		                  : nc + d_dq.row[ k - d_work.n ] ] =
    d_work.sense[ k ];
  }
 else
  if( d_ws_n == numcols )
   st->col_stat = d_ws;

 get_col_bounds( *st );
 if( st->col_stat.empty() && st->bnd_col.empty() ) {
  delete st;
  return( nullptr );
  }
 return( st );
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::put_State( const State & state )
{
 auto st = dynamic_cast< const MILPSolverState * >( & state );
 if( ( ! st ) || ( st->solver != classname() ) )
  return;

 put_col_bounds( *st );
 if( st->col_stat.size() != std::size_t( numcols + numrows ) )
  return;

 free_workspace();  // which would otherwise overwrite d_ws
 d_ws = st->col_stat;
 d_ws_n = numcols;
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::put_State( State && state )
{
 auto st = dynamic_cast< MILPSolverState * >( & state );
 if( ( ! st ) || ( st->solver != classname() ) )
  return;

 put_col_bounds( *st );
 if( st->col_stat.size() != std::size_t( numcols + numrows ) )
  return;

 free_workspace();  // which would otherwise overwrite d_ws
 d_ws = std::move( st->col_stat );
 d_ws_n = numcols;
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::descent_ray( void )
{
 const int n = d_n;
 if( n == 0 )
  return( false );

 using RowMatrix = Eigen::Matrix< double , Eigen::Dynamic , Eigen::Dynamic ,
				  Eigen::RowMajor >;
 const Eigen::Map< const RowMatrix > H( d_dq.H.data() , n , n );
 const Eigen::Map< const Eigen::VectorXd > f( d_dq.f.data() , n );

 // an orthonormal basis N of the kernel of H
 const Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd > es( H );
 if( es.info() != Eigen::Success )
  return( false );
 const auto & ev = es.eigenvalues();  // in increasing order
 const double ktol = DAQP_KER_TOL *
                     std::max( 1.0 , std::abs( ev( n - 1 ) ) );
 int k = 0;
 while( ( k < n ) && ( ev( k ) <= ktol ) )
  ++k;
 if( k == 0 )
  return( false );
 const Eigen::MatrixXd N = es.eigenvectors().leftCols( k );

 // the cone of the finite bounds and sides as G y <= 0, d = N y, the
 // bounds first and then the rows, as in d_bl and d_bu
 const Eigen::Map< const RowMatrix > A( d_dq.A.empty() ? nullptr
                                                     : d_dq.A.data() ,
                                        d_m - n , n );
 const RowMatrix AN = A * N;
 std::vector< double > G;
 for( int i = 0 ; i < d_m ; ++i )
  for( double s : { -1.0 , 1.0 } ) {
   if( ( s < 0 ) ? ( d_bl[ i ] <= - DAQP_INF ) : ( d_bu[ i ] >= DAQP_INF ) )
    continue;
   for( int h = 0 ; h < k ; ++h )
    G.push_back( s * ( ( i < n ) ? N( i , h ) : AN( i - n , h ) ) );
   }
 const int mg = G.size() / k;

 // the projection of - f on the cone: min f' N y + y' y / 2 : G y <= 0
 Eigen::MatrixXd I = Eigen::MatrixXd::Identity( k , k );
 Eigen::VectorXd g = N.transpose() * f;
 std::vector< double > gu( mg , 0 ) , gl( mg , - DAQP_INF );
 std::vector< int > sense( mg , 0 );
 DAQPProblem qp{};
 qp.n = k;
 qp.m = mg;
 qp.ms = 0;
 qp.H = I.data();
 qp.f = g.data();
 qp.A = G.empty() ? nullptr : G.data();
 qp.bupper = gu.data();
 qp.blower = gl.data();
 qp.sense = sense.data();
 DAQPSettings settings;
 daqp_default_settings( & settings );
 Eigen::VectorXd y = Eigen::VectorXd::Zero( k );
 std::vector< double > lam( mg , 0 );
 DAQPResult res{};
 res.x = y.data();
 res.lam = lam.data();
 timed( ePhaseSolve , [ & ] {
	 daqp_quadprog( & res , & qp , & settings ); } );
 elapsed_iter += res.iter;
 if( decode_exitflag( res.exitflag ) != kOK )
  return( false );

 // the direction, scaled to unit infinity norm, checked on the problem
 Eigen::VectorXd d = N * y;
 const double dn = d.lpNorm< Eigen::Infinity >();
 const double ptol = settings.primal_tol;
 if( dn <= ptol )
  return( false );
 d /= dn;
 if( f.dot( d ) >= - ptol * std::max( 1.0 , f.lpNorm< Eigen::Infinity >() ) )
  return( false );
 if( ( H * d ).lpNorm< Eigen::Infinity >() >
     ktol * std::sqrt( double( n ) ) )
  return( false );
 const Eigen::VectorXd Ad = A * d;
 for( int i = 0 ; i < d_m ; ++i ) {
  const double di = ( i < n ) ? d( i ) : Ad( i - n );
  if( ( ( d_bl[ i ] > - DAQP_INF ) && ( di < - ptol ) ) ||
      ( ( d_bu[ i ] < DAQP_INF ) && ( di > ptol ) ) )
   return( false );
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::free_workspace( void )
{
 if( ! d_has_work )
  return;

 // the working set, for the next start, on all the columns and rows of
 // MILPSolver (0 on those that DAQP has not been given)
 const int nc = d_dq.pos.size();
 d_ws.assign( nc + d_dq.rpos.size() , 0 );
 for( int k = 0 ; k < d_work.m ; ++k )
  d_ws[ ( k < d_work.n ) ? d_dq.col[ k ]
                         : nc + d_dq.row[ k - d_work.n ] ] =
   d_work.sense[ k ];
 d_ws_n = nc;

 d_work.settings = nullptr;  // they are ours
 free_daqp_workspace( & d_work );
 free_daqp_ldp( & d_work );
 d_has_work = false;
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::solved( void ) const
{
 return( decode_exitflag( d_exitflag ) == kOK );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

Solver::OFValue DAQPMILPSolver::get_lb( void )
{
 if( solved() )
  return( safe_bound_or( d_sign * d_fval + constant_value , true ) );

 switch( sol_status ) {
  case( kInfeasible ): return( objsense == -1 ? - Inf< OFValue >()
			                       : Inf< OFValue >() );
  case( kUnbounded ):  return( objsense == -1 ? Inf< OFValue >()
			                       : - Inf< OFValue >() );
  default:             return( - Inf< OFValue >() );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue DAQPMILPSolver::get_ub( void )
{
 if( solved() )
  return( safe_bound_or( d_sign * d_fval + constant_value , false ) );

 switch( sol_status ) {
  case( kInfeasible ): return( objsense == -1 ? - Inf< OFValue >()
			                       : Inf< OFValue >() );
  case( kUnbounded ):  return( objsense == -1 ? Inf< OFValue >()
			                       : - Inf< OFValue >() );
  default:             return( Inf< OFValue >() );
  }
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue DAQPMILPSolver::get_var_value( void )
{
 return( objsense == -1 ? get_lb() : get_ub() );
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::get_col_solution( std::vector< double > & x )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! solved() )
  throw( std::logic_error( "DAQPMILPSolver::get_col_solution: "
			   "no solution available" ) );

 x = dense_qp_x( d_dq , d_x.data() );
 zero_backend_cols( x );  // the columns of the back-end
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 std::vector< double > x;
 get_col_solution( x );
 MILPSolver::write_var_solution( x , solc );
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::is_dual_feasible( void )
{
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! solved() )
  throw( std::logic_error( "DAQPMILPSolver::get_dual_solution: "
			   "no solution available" ) );

 // DAQP has H x + f + A' lam = 0, with lam > 0 on an active upper side and
 // lam < 0 on an active lower one, for the problem it minimizes: the
 // multipliers of the problem of the Block are - lam for a minimization
 // and lam for a maximization, whose Objective DAQP has been given negated
 // and 0 on a row that DAQP has not been given; on a fixed column, the
 // multiplier of its bound is the one that makes its component of
 // H x + f + A' lam zero
 std::vector< double > pi( numrows , 0 );
 for( int r = d_n ; r < d_m ; ++r )
  pi[ d_dq.row[ r - d_n ] ] = - d_sign * d_lam[ r ];

 std::vector< double > rc( numcols , 0 );
 for( int k = 0 ; k < d_n ; ++k )
  rc[ d_dq.col[ k ] ] = - d_sign * d_lam[ k ];
 dense_qp_fixed_rc( d_dq , dense_qp_x( d_dq , d_x.data() ) , pi , rc );

 MILPSolver::write_dual_solution( pi , rc , solc );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ): d_max_iter = std::max( value , 0 ); return;
  case( intLogVerb ): log_verbosity = value;              return;
  case( intDAQPWarmStart ):   d_warm_start = bool( value );       return;
  case( intDAQPEqReduction ):
 #ifdef DAQP_EQ_REDUCTION_AUTO
   d_settings.eq_reduction = value;
 #endif
   return;
  case( intDAQPCycleTol ):    d_settings.cycle_tol = value;       return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblMaxTime ): d_max_time = std::max( value , 0.0 ); return;
  case( dblFAccSol ):     d_settings.primal_tol = value;  return;
  case( dblDAQPDualTol ): d_settings.dual_tol = value;    return;
  case( dblDAQPZeroTol ): d_settings.zero_tol = value;    return;
  case( dblDAQPPivotTol ): d_settings.pivot_tol = value;  return;
  case( dblDAQPEpsProx ): d_settings.eps_prox = value;    return;
  case( dblDAQPEtaProx ): d_settings.eta_prox = value;    return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

int DAQPMILPSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intDAQPWarmStart ):   return( 1 );
  case( intDAQPEqReduction ):
 #ifdef DAQP_EQ_REDUCTION_AUTO
   return( DAQP_EQ_REDUCTION_AUTO );
 #else
   return( 0 );
 #endif
  case( intDAQPCycleTol ):    return( DAQP_DEFAULT_CYCLE_TOL );
  }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double DAQPMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblFAccSol ):      return( DAQP_DEFAULT_PRIM_TOL );
  case( dblDAQPDualTol ):  return( DAQP_DEFAULT_DUAL_TOL );
  case( dblDAQPZeroTol ):  return( DAQP_DEFAULT_ZERO_TOL );
  case( dblDAQPPivotTol ): return( DAQP_DEFAULT_PIVOT_TOL );
  case( dblDAQPEpsProx ):  return( DAQP_DEFAULT_EPS_PROX );
  case( dblDAQPEtaProx ):  return( DAQP_DEFAULT_ETA );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int DAQPMILPSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ): return( d_max_iter );
  case( intLogVerb ): return( log_verbosity );
  case( intDAQPWarmStart ):   return( d_warm_start );
  case( intDAQPEqReduction ):
 #ifdef DAQP_EQ_REDUCTION_AUTO
   return( d_settings.eq_reduction );
 #else
   return( 0 );
 #endif
  case( intDAQPCycleTol ):    return( d_settings.cycle_tol );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double DAQPMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ): return( d_max_time );
  case( dblFAccSol ):      return( d_settings.primal_tol );
  case( dblDAQPDualTol ):  return( d_settings.dual_tol );
  case( dblDAQPZeroTol ):  return( d_settings.zero_tol );
  case( dblDAQPPivotTol ): return( d_settings.pivot_tol );
  case( dblDAQPEpsProx ):  return( d_settings.eps_prox );
  case( dblDAQPEtaProx ):  return( d_settings.eta_prox );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type DAQPMILPSolver::int_par_str2idx( const std::string & name )
 const
{
 auto it = std::find( DAQP_int_pars_str.begin() , DAQP_int_pars_str.end() ,
		      name );
 if( it != DAQP_int_pars_str.end() )
  return( intLastAlgParMRS + ( it - DAQP_int_pars_str.begin() ) );

 return( MILPRelaxationSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & DAQPMILPSolver::int_par_idx2str( idx_type idx ) const
{
 if( ( idx >= intLastAlgParMRS ) && ( idx < intLastAlgParDAQP ) )
  return( DAQP_int_pars_str[ idx - intLastAlgParMRS ] );

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type DAQPMILPSolver::dbl_par_str2idx( const std::string & name )
 const
{
 auto it = std::find( DAQP_dbl_pars_str.begin() , DAQP_dbl_pars_str.end() ,
		      name );
 if( it != DAQP_dbl_pars_str.end() )
  return( dblLastAlgParMRS + ( it - DAQP_dbl_pars_str.begin() ) );

 return( MILPRelaxationSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & DAQPMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 if( ( idx >= dblLastAlgParMRS ) && ( idx < dblLastAlgParDAQP ) )
  return( DAQP_dbl_pars_str[ idx - dblLastAlgParMRS ] );

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File DAQPMILPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
