/*--------------------------------------------------------------------------*/
/*----------------------- File ClarabelMILPSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the ClarabelMILPSolver class, which implements the
 * MILPSolver interface for convex Quadratic Programs with linear
 * constraints using the interior-point solver Clarabel.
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
#include <utility>

#include "ClarabelMILPSolver.h"

extern "C" {
#include <clarabel.h>
}

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static const std::array< std::string , 2 > Clarabel_dbl_pars_str = {
 "dblClarabelInfeasAbsTol" , "dblClarabelInfeasRelTol" };

// the value from which a side is infinite, that of the presolve of Clarabel

static constexpr double ClarabelInf = 1e20;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

// the default settings of Clarabel

static const ClarabelDefaultSettings_f64 & clarabel_defaults( void )
{
 static const ClarabelDefaultSettings_f64 dflt =
  clarabel_DefaultSettings_f64_default();
 return( dflt );
 }

/*--------------------------------------------------------------------------*/

// the triplets ( column , row , value ) in compressed sparse column format
// with the given number of columns, sorted by row in each column and with
// the duplicates summed

static void triplets_to_csc( std::vector< std::pair< std::pair< int , int > ,
			                             double > > & t ,
			     int ncols , std::vector< std::uintptr_t > & beg ,
			     std::vector< std::uintptr_t > & ind ,
			     std::vector< double > & val )
{
 std::sort( t.begin() , t.end() ,
	    []( const auto & a , const auto & b ) {
	     return( a.first < b.first );
	     } );

 beg.assign( ncols + 1 , 0 );
 ind.clear();
 val.clear();
 ind.reserve( t.size() );
 val.reserve( t.size() );
 for( std::size_t k = 0 ; k < t.size() ; ) {
  const auto pos = t[ k ].first;
  double v = 0;
  for( ; ( k < t.size() ) && ( t[ k ].first == pos ) ; ++k )
   v += t[ k ].second;
  if( v == 0 )
   continue;
  ind.push_back( pos.second );
  val.push_back( v );
  ++beg[ pos.first + 1 ];
  }

 for( int j = 0 ; j < ncols ; ++j )
  beg[ j + 1 ] += beg[ j ];
 }

/*--------------------------------------------------------------------------*/

// a pointer that is never null, as Clarabel wants, to the data of a vector

template< class T >
static const T * nonnull( const std::vector< T > & v )
{
 static const T dummy{};
 return( v.empty() ? & dummy : v.data() );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- FACTORY MANAGEMENT -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( ClarabelMILPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

ClarabelMILPSolver::ClarabelMILPSolver( void ) : MILPRelaxationSolver()
{
 const auto & dflt = clarabel_defaults();
 d_max_iter = dflt.max_iter;
 d_max_threads = int( dflt.max_threads );
 d_tol_gap_abs = dflt.tol_gap_abs;
 d_tol_gap_rel = dflt.tol_gap_rel;
 d_tol_feas = dflt.tol_feas;
 d_tol_infeas_abs = dflt.tol_infeas_abs;
 d_tol_infeas_rel = dflt.tol_infeas_rel;
 }

/*--------------------------------------------------------------------------*/

ClarabelMILPSolver::~ClarabelMILPSolver()
{
 free_solver();
 }

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( what );
 free_solver();
 d_cb.clear();
 d_cslot.clear();
 d_crow.clear();
 d_alpha.clear();
 d_n = d_m = d_meq = 0;
 d_loaded = false;
 d_status = 0;
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::load_problem( void )
{
 MILPSolver::load_problem();

 if( numquadrows > 0 )
  refuse( quad_rows_refusal() );

 if( ( int_vars > 0 ) && ( relax_int_vars == 0 ) )
  refuse( "ClarabelMILPSolver::load_problem: integer "
	  "variables are only supported if relaxed "
	  "(intRelaxIntVars)" );

 make_data();
 f_changed = 0;
 d_status = 0;

 }  // end( ClarabelMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::make_data( void )
{
 const int n = numcols;
 d_n = n;
 d_sign = ( objsense == -1 ) ? -1 : 1;  // Clarabel minimizes

 // the objective: c' x + sum_j q_j x_j^2 + sum_k ndq_k x_i x_j is
 // 1/2 x' P x + q' x with P_jj = 2 q_j and P_ij = P_ji = ndq_k, of which
 // Clarabel only wants the upper triangle
 make_q();

 std::vector< std::pair< std::pair< int , int > , double > > t;
 t.reserve( n + ndq_objective.size() );
 for( int j = 0 ; j < n ; ++j )
  if( q_objective[ j ] != 0 )
   t.push_back( { { j , j } , d_sign * 2 * q_objective[ j ] } );
 for( std::size_t k = 0 ; k < ndq_objective.size() ; ++k ) {
  const int i = ndq_rowind[ k ];
  const int j = ndq_colind[ k ];
  const double v = d_sign * ndq_objective[ k ];
  if( i == j )
   t.push_back( { { i , i } , 2 * v } );
  else
   t.push_back( { { std::max( i , j ) , std::min( i , j ) } , v } );
  }
 triplets_to_csc( t , n , d_Pbeg , d_Pind , d_Pval );

 // the rows of A and their sides
 make_sides( d_up , d_lo , d_b , d_meq );

 // the columns of A, from those of MILPSolver and from the bounds
 t.clear();
 std::size_t nnz = n;
 for( int j = 0 ; j < n ; ++j )
  nnz += matcnt[ j ];
 t.reserve( 2 * nnz );
 auto add = [ & ]( int k , int j , double v ) {
  if( d_up[ k ] >= 0 )
   t.push_back( { { j , d_up[ k ] } , v } );
  if( d_lo[ k ] >= 0 )
   t.push_back( { { j , d_lo[ k ] } , - v } );
  };

 for( int j = 0 ; j < n ; ++j ) {
  add( j , j , 1 );
  for( int k = matbeg[ j ] ; k < matbeg[ j ] + matcnt[ j ] ; ++k )
   add( n + matind[ k ] , j , matval[ k ] );
  }

 // the rows of the cones, after those of the nonnegative orthant
 make_cones( t , d_b.size() );
 d_b.insert( d_b.end() , d_cb.begin() , d_cb.end() );
 d_m = d_b.size();

 triplets_to_csc( t , n , d_Abeg , d_Aind , d_Aval );

 d_x.assign( n , 0 );
 d_z.assign( d_m , 0 );
 d_loaded = true;
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::make_q( void )
{
 d_q.resize( d_n );
 for( int j = 0 ; j < d_n ; ++j )
  d_q[ j ] = d_sign * objective[ j ];
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::make_sides( std::vector< int > & up ,
				     std::vector< int > & lo ,
				     std::vector< double > & b ,
				     int & meq ) const
{
 // the sides of each constraint, the bounds first and then the rows, an
 // infinite one being none
 const int nc = numcols + numrows;
 std::vector< double > l( nc ) , u( nc );
 for( int j = 0 ; j < numcols ; ++j ) {
  l[ j ] = lb[ j ];
  u[ j ] = ub[ j ];
  }
 for( int i = 0 ; i < numrows ; ++i )
  row_sides( i , l[ numcols + i ] , u[ numcols + i ] );

 // the rows of A: a constraint with equal and finite sides is a row of the
 // zero cone, each other finite side a row of the nonnegative orthant, the
 // upper one as a' x + s = u and the lower one as - a' x + s = - l
 auto is_eq = [ & ]( int k ) {
  return( ( l[ k ] == u[ k ] ) && ( std::abs( u[ k ] ) < ClarabelInf ) );
  };

 up.assign( nc , -1 );
 lo.assign( nc , -1 );
 b.clear();
 for( int k = 0 ; k < nc ; ++k )
  if( is_eq( k ) ) {
   up[ k ] = b.size();
   b.push_back( u[ k ] );
   }
 meq = b.size();

 for( int k = 0 ; k < nc ; ++k ) {
  if( is_eq( k ) )
   continue;
  if( u[ k ] < ClarabelInf ) {
   up[ k ] = b.size();
   b.push_back( u[ k ] );
   }
  if( l[ k ] > - ClarabelInf ) {
   lo[ k ] = b.size();
   b.push_back( - l[ k ] );
   }
  }
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::make_cones(
		std::vector< std::pair< std::pair< int , int > , double > > & t ,
		int row0 )
{
 d_cb.clear();
 d_cslot.clear();
 d_crow.clear();
 d_alpha.clear();

 // the row r of Clarabel of a cone is sum_i f_i ( F_i x + g_i ) over the
 // pairs ( i , f_i ) of the rows of the ConeConstraint that make it
 const double sq2 = std::sqrt( 2.0 );
 std::vector< std::pair< int , double > > comb;
 std::vector< int > beg , ind;
 std::vector< double > val , g;
 for( int slot = 0 ; slot < int( v_cone.size() ) ; ++slot ) {
  const auto c = v_cone[ slot ];
  if( ( ! c ) || c->is_relaxed() )
   continue;
  const int k = c->get_dimension();
  const int kind = c->get_cone_kind();
  cone_map( slot , beg , ind , val , g );
  d_cslot.push_back( slot );
  d_crow.push_back( row0 + d_cb.size() );
  const double alpha = ( kind == ConeConstraint::ePowerCone ) ?
   static_cast< const PowerConeConstraint * >( c )->get_alpha() : 0;
  d_alpha.push_back( { alpha , 1 - alpha } );

  for( int r = 0 ; r < k ; ++r ) {
   comb.clear();
   if( kind == ConeConstraint::eRotatedSOCone ) {
    if( r < 2 ) {  // u + v and u - v
     comb.emplace_back( 0 , 1.0 );
     comb.emplace_back( 1 , r == 0 ? 1.0 : -1.0 );
     }
    else
     comb.emplace_back( r , sq2 );
    }
   else
    if( kind == ConeConstraint::eExpCone )  // ( r , s , t ) in Clarabel
     comb.emplace_back( 2 - r , 1.0 );
    else
     comb.emplace_back( r , 1.0 );

   const int row = row0 + d_cb.size();
   double b = 0;
   for( const auto & [ i , f ] : comb ) {
    b += f * g[ i ];
    for( int p = beg[ i ] ; p < beg[ i + 1 ] ; ++p )
     t.push_back( { { ind[ p ] , row } , - f * val[ p ] } );
    }
   d_cb.push_back( b );
   }
  }
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::write_cone_duals( double s ,
					   std::vector< double > * dj )
{
 // the relaxed ones were not given to Clarabel
 for( auto c : v_cone )
  if( c && c->is_relaxed() )
   if( auto vc = memo_cast< VectorConeConstraint * >( c ) )
    vc->set_dual( nullptr );

 const double sq2 = std::sqrt( 2.0 );
 std::vector< double > a;
 std::vector< int > beg , ind;
 std::vector< double > val , g;
 for( std::size_t i = 0 ; i < d_cslot.size() ; ++i ) {
  auto c = memo_cast< VectorConeConstraint * >( v_cone[ d_cslot[ i ] ] );
  if( ! c )
   continue;
  const int k = c->get_dimension();
  const double * z = d_z.data() + d_crow[ i ];

  // a = M^T z, the multiplier of F x + g
  a.assign( k , 0 );
  switch( c->get_cone_kind() ) {
   case( ConeConstraint::eRotatedSOCone ):
    a[ 0 ] = z[ 0 ] + z[ 1 ];
    a[ 1 ] = z[ 0 ] - z[ 1 ];
    for( int r = 2 ; r < k ; ++r )
     a[ r ] = sq2 * z[ r ];
    break;
   case( ConeConstraint::eExpCone ):
    for( int r = 0 ; r < k ; ++r )
     a[ 2 - r ] = z[ r ];
    break;
   default:
    std::copy( z , z + k , a.begin() );
   }

  if( dj ) {
   cone_map( d_cslot[ i ] , beg , ind , val , g );
   for( int r = 0 ; r < k ; ++r )
    for( int p = beg[ r ] ; p < beg[ r + 1 ] ; ++p )
     ( *dj )[ ind[ p ] ] -= val[ p ] * a[ r ];
   }

  for( auto & d : a )
   d *= - s;
  c->set_dual( a );
  }
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::update_data( void )
{
 // a new sense changes P as well, and new sides that change which of them
 // are rows of A, or in which cone, change A: the data are made again
 if( f_changed & kSense ) {
  make_data();
  return;
  }
 const bool sides = f_changed & ( kBounds | kSides );
 if( sides ) {
  std::vector< int > up , lo;
  std::vector< double > b;
  int meq;
  make_sides( up , lo , b , meq );
  if( ( meq != d_meq ) || ( up != d_up ) || ( lo != d_lo ) ) {
   make_data();
   return;
   }
  b.insert( b.end() , d_cb.begin() , d_cb.end() );
  d_b = std::move( b );
  }
 if( f_changed & kObj )
  make_q();

 // the solver of Clarabel already set up, if any, is given the new vectors
 // [see guts_of_compute()]
 if( d_loaded || ( ! d_solver ) )
  return;
 if( f_changed & kObj )
  clarabel_DefaultSolver_f64_update_q( d_solver , nonnull( d_q ) ,
				       d_q.size() );
 if( sides )
  clarabel_DefaultSolver_f64_update_b( d_solver , nonnull( d_b ) ,
				       d_b.size() );
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::free_solver( void )
{
 if( d_solver )
  clarabel_DefaultSolver_f64_free( d_solver );
 d_solver = nullptr;
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE MODEL -----------------------*/
/*--------------------------------------------------------------------------*/

int ClarabelMILPSolver::guts_of_compute( void )
{
 // the data changed in place since the last solve [see updates_in_place()]
 if( f_changed ) {
  update_data();
  f_changed = 0;
  }

 d_status = ClarabelUnsolved;
 if( ( ! d_loaded ) && ( ! d_solver ) )  // no problem has been loaded
  return( sol_status = kError );

 // a time limit of 0 is the smallest positive one
 ClarabelDefaultSettings_f64 settings = clarabel_defaults();
 settings.max_iter = d_max_iter;
 settings.max_threads = uint32_t( d_max_threads );
 // (what is left of dblMaxTime, the limit of the whole compute() [see
 // MILPSolver::time_left()])
 settings.time_limit = ( d_max_time < Inf< double >() ) ?
  std::max( time_left( d_max_time ) ,
            std::numeric_limits< double >::min() ) :
  Inf< double >();
 settings.verbose = ( log_verbosity > 0 );
 settings.tol_gap_abs = d_tol_gap_abs;
 settings.tol_gap_rel = d_tol_gap_rel;
 settings.tol_feas = d_tol_feas;
 settings.tol_infeas_abs = d_tol_infeas_abs;
 settings.tol_infeas_rel = d_tol_infeas_rel;
 // the data of a solver that is kept are changed in place, which Clarabel
 // only allows if its presolve has not reduced the problem
 settings.presolve_enable = false;

 // the solver is kept between two solves, and set up again if the problem
 // has been loaded again or the settings, which it does not change, have
 const std::array< double , 8 > key = {
  double( settings.max_iter ) , settings.time_limit ,
  double( settings.verbose ) , settings.tol_gap_abs , settings.tol_gap_rel ,
  settings.tol_feas , settings.tol_infeas_abs , settings.tol_infeas_rel };
 if( d_loaded || ( ! d_solver ) || ( key != d_key ) ) {
  free_solver();

  ClarabelCscMatrix_f64 P , A;
  clarabel_CscMatrix_f64_init( & P , d_n , d_n , d_Pbeg.data() ,
			       nonnull( d_Pind ) , nonnull( d_Pval ) );
  clarabel_CscMatrix_f64_init( & A , d_m , d_n , d_Abeg.data() ,
			       nonnull( d_Aind ) , nonnull( d_Aval ) );

  std::vector< ClarabelSupportedConeT_f64 > cones;
  if( d_meq > 0 ) {
   ClarabelSupportedConeT_f64 c{};
   c.tag = ClarabelZeroConeT_Tag;
   c.zero_cone_t = d_meq;
   cones.push_back( c );
   }
  const int mcone = d_cb.size();
  if( d_m - mcone > d_meq ) {
   ClarabelSupportedConeT_f64 c{};
   c.tag = ClarabelNonnegativeConeT_Tag;
   c.nonnegative_cone_t = d_m - mcone - d_meq;
   cones.push_back( c );
   }

  // the ConeConstraint, whose tags are set by hand since the macros of
  // Clarabel are compound literals, which C++ does not have
  for( std::size_t i = 0 ; i < d_cslot.size() ; ++i ) {
   const auto cone = v_cone[ d_cslot[ i ] ];
   const auto k = cone->get_dimension();
   ClarabelSupportedConeT_f64 c{};
   switch( cone->get_cone_kind() ) {
    case( ConeConstraint::eSOCone ):
    case( ConeConstraint::eRotatedSOCone ):
     c.tag = ClarabelSecondOrderConeT_Tag;
     c.second_order_cone_t = k;
     break;
    case( ConeConstraint::eExpCone ):
     c.tag = ClarabelExponentialConeT_Tag;
     break;
    default:  // the power cone
     if( k == 3 ) {
      c.tag = ClarabelPowerConeT_Tag;
      c.power_cone_t = d_alpha[ i ][ 0 ];
      }
     else {
      c.tag = ClarabelGenPowerConeT_Tag;
      c.genpow_cone_alpha_t = d_alpha[ i ].data();
      c.genpow_cone_dim1_t = 2;
      c.genpow_cone_dim2_t = k - 2;
      }
    }
   cones.push_back( c );
   }

  d_solver = timed( ePhaseSetup , [ & ] {
   return( clarabel_DefaultSolver_f64_new( & P , nonnull( d_q ) , & A ,
					   nonnull( d_b ) , cones.size() ,
					   nonnull( cones ) ,
					   & settings ) ); } );
  if( ! d_solver )  // the data are not accepted (Clarabel says why)
   return( sol_status = kError );
  d_key = key;
  d_loaded = false;
  }

 timed( ePhaseSolve , [ this ] {
	 clarabel_DefaultSolver_f64_solve( d_solver ); } );
 const auto sol = clarabel_DefaultSolver_f64_solution( d_solver );
 d_status = sol.status;
 // x is also the ray of a dual infeasible problem, and z the certificate of
 // a primal infeasible one
 if( solved() || ( d_status == ClarabelDualInfeasible ) )
  std::copy( sol.x , sol.x + d_n , d_x.begin() );
 if( solved() || ( d_status == ClarabelPrimalInfeasible ) )
  std::copy( sol.z , sol.z + d_m , d_z.begin() );

 // the value is computed here rather than taken from Clarabel, so that it
 // is that of the solution which is given out
 d_fval = 0;
 if( solved() )
  for( int j = 0 ; j < d_n ; ++j ) {
   d_fval += d_q[ j ] * d_x[ j ];
   for( auto k = d_Pbeg[ j ] ; k < d_Pbeg[ j + 1 ] ; ++k ) {
    const auto i = d_Pind[ k ];
    d_fval += ( i == csc_idx( j ) ? 0.5 : 1 ) * d_Pval[ k ] *
              d_x[ i ] * d_x[ j ];
    }
   }

 return( sol_status = decode_status( d_status ) );

 }  // end( ClarabelMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

int ClarabelMILPSolver::decode_status( int status )
{
 switch( status ) {
  case( ClarabelSolved ):             return( kOK );
  case( ClarabelAlmostSolved ):       return( kLowPrecision );
  case( ClarabelPrimalInfeasible ):   return( kInfeasible );
  case( ClarabelDualInfeasible ):     return( kUnbounded );
  case( ClarabelMaxIterations ):      return( kStopIter );
  case( ClarabelMaxTime ):            return( kStopTime );
  default:                            return( kError );
  }
 }

/*--------------------------------------------------------------------------*/

bool ClarabelMILPSolver::solved( void ) const
{
 return( ( d_status == ClarabelSolved ) ||
	 ( d_status == ClarabelAlmostSolved ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

Solver::OFValue ClarabelMILPSolver::get_lb( void )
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

Solver::OFValue ClarabelMILPSolver::get_ub( void )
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

bool ClarabelMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue ClarabelMILPSolver::get_var_value( void )
{
 return( objsense == -1 ? get_lb() : get_ub() );
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! solved() )
  throw( std::logic_error( "ClarabelMILPSolver::get_var_solution: "
			   "no solution available" ) );

 MILPSolver::write_var_solution( d_x , solc );
 }

/*--------------------------------------------------------------------------*/

bool ClarabelMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

bool ClarabelMILPSolver::is_dual_feasible( void )
{
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! solved() )
  throw( std::logic_error( "ClarabelMILPSolver::get_dual_solution: "
			   "no solution available" ) );

 // Clarabel has P x + q + A' z = 0, with z >= 0 on the nonnegative orthant:
 // a constraint whose upper side is the row a' x + s = u and whose lower
 // side is the row - a' x + s = - l has multiplier lam = z_u - z_l (z on
 // its row if it is an equality), positive on an active upper side and
 // negative on an active lower one, for the problem Clarabel minimizes;
 // the multipliers of the problem of the Block are - lam for a
 // minimization and lam for a maximization, whose Objective Clarabel has
 // been given negated
 auto lam = [ & ]( int k ) {
  double l = 0;
  if( d_up[ k ] >= 0 )
   l += d_z[ d_up[ k ] ];
  if( d_lo[ k ] >= 0 )
   l -= d_z[ d_lo[ k ] ];
  return( - d_sign * l );
  };

 std::vector< double > rc( d_n );
 for( int j = 0 ; j < d_n ; ++j )
  rc[ j ] = lam( j );

 std::vector< double > pi( numrows );
 for( int i = 0 ; i < numrows ; ++i )
  pi[ i ] = lam( d_n + i );

 MILPSolver::write_dual_solution( pi , rc , solc );
 write_cone_duals( d_sign , nullptr );
 }

/*--------------------------------------------------------------------------*/

bool ClarabelMILPSolver::has_var_direction( void )
{
 // d_loaded is true while d_solver is not up to date with the data
 return( d_solver && ( ! d_loaded ) && ( d_status == ClarabelDualInfeasible ) );
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::get_var_direction( Configuration * dirc )
{
 if( ! has_var_direction() )
  throw( std::logic_error( "ClarabelMILPSolver::get_var_direction: "
			   "no unbounded direction available" ) );

 // P x = 0 and q' x < 0 for the problem Clarabel minimizes, whose q is
 // that of the Block negated for a maximization: x is a ray of the Block
 MILPSolver::write_var_solution( d_x , dirc );
 }

/*--------------------------------------------------------------------------*/

bool ClarabelMILPSolver::has_dual_direction( void )
{
 // d_loaded is true while d_solver is not up to date with the data
 return( d_solver && ( ! d_loaded ) && ( d_status == ClarabelPrimalInfeasible ) );
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::get_dual_direction( Configuration * dirc )
{
 if( ! has_dual_direction() )
  throw( std::logic_error( "ClarabelMILPSolver::get_dual_direction: "
			   "no dual unbounded direction available" ) );

 // A' z = 0 and b' z < 0: the multiplier of a constraint is that of its
 // lower side minus that of its upper one, nonnegative where the lower side
 // is used, which is the sign of the Farkas certificates of the other
 // :MILPSolver, and the value of the certificate is - b' z
 auto y = [ & ]( int k ) {
  double v = 0;
  if( d_lo[ k ] >= 0 )
   v += d_z[ d_lo[ k ] ];
  if( d_up[ k ] >= 0 )
   v -= d_z[ d_up[ k ] ];
  return( v );
  };

 double value = 0;
 for( int r = 0 ; r < d_m ; ++r )
  value -= d_b[ r ] * d_z[ r ];

 std::vector< double > pi( numrows );
 for( int i = 0 ; i < numrows ; ++i )
  pi[ i ] = y( d_n + i );

 // the multipliers of the columns, - A' y, those of the ray of the
 // homogeneous system, computed out of the matrix so that they are those
 // of y exactly
 std::vector< double > dj( d_n , 0 );
 for( int j = 0 ; j < d_n ; ++j )
  for( int k = matbeg[ j ] ; k < matbeg[ j ] + matcnt[ j ] ; ++k )
   dj[ j ] -= matval[ k ] * pi[ matind[ k ] ];

 // the ConeConstraint, whose b is already in the value; their duals are
 // written in the convention of the sense, as write_dual_solution() writes
 // those of the rows of a direction
 write_cone_duals( d_sign , & dj );

 f_dual_direction_value = value;

 MILPSolver::write_dual_solution( pi , dj , dirc , true );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ):   d_max_iter = std::max( value , 0 );    return;
  case( intMaxThread ): d_max_threads = std::max( value , 0 ); return;
  case( intLogVerb ):   log_verbosity = value;                 return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void ClarabelMILPSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblMaxTime ): d_max_time = std::max( value , 0.0 ); return;
  case( dblAbsAcc ):  d_tol_gap_abs = value;                return;
  case( dblRelAcc ):  d_tol_gap_rel = value;                return;
  case( dblFAccSol ): d_tol_feas = value;                   return;
  case( dblClarabelInfeasAbsTol ): d_tol_infeas_abs = value; return;
  case( dblClarabelInfeasRelTol ): d_tol_infeas_rel = value; return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

int ClarabelMILPSolver::get_dflt_int_par( idx_type par ) const
{
 if( par == intMaxIter )
  return( clarabel_defaults().max_iter );
 if( par == intMaxThread )
  return( int( clarabel_defaults().max_threads ) );

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double ClarabelMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 const auto & dflt = clarabel_defaults();
 switch( par ) {
  case( dblAbsAcc ):               return( dflt.tol_gap_abs );
  case( dblRelAcc ):               return( dflt.tol_gap_rel );
  case( dblFAccSol ):              return( dflt.tol_feas );
  case( dblClarabelInfeasAbsTol ): return( dflt.tol_infeas_abs );
  case( dblClarabelInfeasRelTol ): return( dflt.tol_infeas_rel );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int ClarabelMILPSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ):   return( d_max_iter );
  case( intMaxThread ): return( d_max_threads );
  case( intLogVerb ):   return( log_verbosity );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double ClarabelMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ):              return( d_max_time );
  case( dblAbsAcc ):               return( d_tol_gap_abs );
  case( dblRelAcc ):               return( d_tol_gap_rel );
  case( dblFAccSol ):              return( d_tol_feas );
  case( dblClarabelInfeasAbsTol ): return( d_tol_infeas_abs );
  case( dblClarabelInfeasRelTol ): return( d_tol_infeas_rel );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type ClarabelMILPSolver::dbl_par_str2idx(
					      const std::string & name ) const
{
 auto it = std::find( Clarabel_dbl_pars_str.begin() ,
		      Clarabel_dbl_pars_str.end() , name );
 if( it != Clarabel_dbl_pars_str.end() )
  return( dblLastAlgParMRS + ( it - Clarabel_dbl_pars_str.begin() ) );

 return( MILPRelaxationSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & ClarabelMILPSolver::dbl_par_idx2str( idx_type idx )
 const
{
 if( ( idx >= dblLastAlgParMRS ) && ( idx < dblLastAlgParClarabel ) )
  return( Clarabel_dbl_pars_str[ idx - dblLastAlgParMRS ] );

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File ClarabelMILPSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
