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

DAQPMILPSolver::DAQPMILPSolver( void ) : MILPSolver()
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
 // the workspace points to the old data, which are about to change; its
 // working set is kept across the clear_problem() of MILPSolver, so that
 // the problem loaded again whole after a Modification starts from it
 free_workspace();
 auto ws = std::move( d_ws );
 const int ws_n = d_ws_n;

 MILPSolver::load_problem();

 d_ws = std::move( ws );
 d_ws_n = ws_n;

 if( numquadrows > 0 )
  throw( std::invalid_argument( "DAQPMILPSolver::load_problem: "
				"quadratic constraints are not supported" ) );

 if( ( int_vars > 0 ) && ( relax_int_vars == 0 ) )
  throw( std::invalid_argument( "DAQPMILPSolver::load_problem: integer "
				"variables are only supported if relaxed "
				"(intRelaxIntVars)" ) );

 // the working set of the previous problem, moved to the columns and rows
 // that are still there [see previous_column_index()], the new ones
 // inactive, so that a solve after columns or rows have been added or
 // removed starts from the previous one as well; it is kept on all the
 // columns and rows of MILPSolver, those that DAQP is not given included
 if( ( d_ws_n >= 0 ) && ( ( d_ws_n != numcols ) ||
			  ( d_ws.size() !=
			    std::size_t( numcols + numrows ) ) ) ) {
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

 make_data();
 f_changed = 0;

 }  // end( DAQPMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::make_data( void )
{
 d_sign = ( objsense == -1 ) ? -1 : 1;  // DAQP minimizes

 // the fixed columns and the free rows are not given to DAQP
 make_dense_qp( d_dq , d_sign , DAQP_INF );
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
 // the columns or the rows of the QP change: it is made again, and DAQP
 // set up again from the working set on the old ones
 if( ! refresh_dense_qp( d_dq ) ) {
  free_workspace();
  make_data();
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

 if( daqp_update_ldp( DAQP_UPDATE_v | DAQP_UPDATE_d , & d_work , & d_qp ) < 0 )
  d_loaded = true;
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE MODEL -----------------------*/
/*--------------------------------------------------------------------------*/

int DAQPMILPSolver::guts_of_compute( void )
{
 // the data changed in place since the last solve [see updates_in_place()]
 if( f_changed ) {
  update_data();
  f_changed = 0;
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
      d_sense[ i ] |= ws & ( DAQP_ACTIVE | 2 );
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
   const int flag = setup_daqp( & d_qp , & d_work , & setup_time );
   if( flag < 0 ) {
    d_work.settings = nullptr;
    free_daqp_workspace( & d_work );
    free_daqp_ldp( & d_work );
    d_exitflag = flag;
    d_loaded = false;
    d_settings.cycle_tol = cycle_tol;
    return( sol_status = decode_exitflag( flag ) );
    }
   d_has_work = true;
   d_loaded = false;
   }
  else
   warm = true;  // the workspace keeps the working set of its last solve

  // DAQP keeps its own iteration limit if none is set, and has no time
  // limit if its own is 0, so that a time limit of 0 is the smallest
  // positive one
  d_settings.iter_limit = ( d_max_iter < Inf< int >() ) ?
   d_max_iter : DAQP_DEFAULT_ITER_LIMIT;
  d_settings.time_limit = ( d_max_time < Inf< double >() ) ?
   std::max( d_max_time , std::numeric_limits< double >::min() ) : 0;

  d_res = DAQPResult{};
  d_res.x = d_x.data();
  d_res.lam = d_lam.data();
  daqp_solve( & d_res , & d_work );
  d_exitflag = d_res.exitflag;
  elapsed_iter += d_res.iter;

  if( ( d_exitflag == DAQP_EXIT_CYCLE ) && ( retry++ < 2 ) ) {
   d_settings.cycle_tol = 10 * std::max( d_settings.cycle_tol , 1 );
   continue;
   }

  if( cold || ( ! warm ) || ( ( d_exitflag != DAQP_EXIT_UNBOUNDED ) &&
                              ( d_exitflag != DAQP_EXIT_INFEASIBLE ) ) )
   break;
  }
 d_settings.cycle_tol = cycle_tol;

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

 return( sol_status = decode_exitflag( d_exitflag ) );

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
 daqp_quadprog( &res , &qp , &settings );
 elapsed_iter += res.iter;
 const bool feasible = ( decode_exitflag( res.exitflag ) == kOK );
 return( feasible );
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
 daqp_quadprog( & res , & qp , & settings );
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
  return( d_sign * d_fval + constant_value );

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
  return( d_sign * d_fval + constant_value );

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
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue DAQPMILPSolver::get_var_value( void )
{
 return( objsense == -1 ? get_lb() : get_ub() );
 }

/*--------------------------------------------------------------------------*/

void DAQPMILPSolver::get_var_solution( Configuration * solc )
{
 if( ! solved() )
  throw( std::logic_error( "DAQPMILPSolver::get_var_solution: "
			   "no solution available" ) );

 MILPSolver::write_var_solution( dense_qp_x( d_dq , d_x.data() ) , solc );
 }

/*--------------------------------------------------------------------------*/

bool DAQPMILPSolver::has_dual_solution( void )
{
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
  case( intDAQPWarmStart ):   d_warm_start = bool( value );       return;
  case( intDAQPEqReduction ):
 #ifdef DAQP_EQ_REDUCTION_AUTO
   d_settings.eq_reduction = value;
 #endif
   return;
  case( intDAQPCycleTol ):    d_settings.cycle_tol = value;       return;
  }

 MILPSolver::set_par( par , value );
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

 MILPSolver::set_par( par , value );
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

 return( MILPSolver::get_dflt_int_par( par ) );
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

 return( MILPSolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int DAQPMILPSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ): return( d_max_iter );
  case( intDAQPWarmStart ):   return( d_warm_start );
  case( intDAQPEqReduction ):
 #ifdef DAQP_EQ_REDUCTION_AUTO
   return( d_settings.eq_reduction );
 #else
   return( 0 );
 #endif
  case( intDAQPCycleTol ):    return( d_settings.cycle_tol );
  }

 return( MILPSolver::get_int_par( par ) );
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

 return( MILPSolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type DAQPMILPSolver::int_par_str2idx( const std::string & name )
 const
{
 auto it = std::find( DAQP_int_pars_str.begin() , DAQP_int_pars_str.end() ,
		      name );
 if( it != DAQP_int_pars_str.end() )
  return( intLastAlgParMILP + ( it - DAQP_int_pars_str.begin() ) );

 return( MILPSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & DAQPMILPSolver::int_par_idx2str( idx_type idx ) const
{
 if( ( idx >= intLastAlgParMILP ) && ( idx < intLastAlgParDAQP ) )
  return( DAQP_int_pars_str[ idx - intLastAlgParMILP ] );

 return( MILPSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type DAQPMILPSolver::dbl_par_str2idx( const std::string & name )
 const
{
 auto it = std::find( DAQP_dbl_pars_str.begin() , DAQP_dbl_pars_str.end() ,
		      name );
 if( it != DAQP_dbl_pars_str.end() )
  return( dblLastAlgParMILP + ( it - DAQP_dbl_pars_str.begin() ) );

 return( MILPSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & DAQPMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 if( ( idx >= dblLastAlgParMILP ) && ( idx < dblLastAlgParDAQP ) )
  return( DAQP_dbl_pars_str[ idx - dblLastAlgParMILP ] );

 return( MILPSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File DAQPMILPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
