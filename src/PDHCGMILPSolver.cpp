/*--------------------------------------------------------------------------*/
/*------------------------ File PDHCGMILPSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the PDHCGMILPSolver class, which implements the
 * MILPSolver interface for convex Quadratic Programs with linear and conic
 * constraints using the first-order primal-dual solver PDHCG.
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
#include <tuple>

#include "PDHCGMILPSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static const std::array< std::string , 11 > PDHCG_int_pars_str = {
 "intPDHCGWarmStart" , "intPDHCGRuizIter" , "intPDHCGCurtisReidIter" ,
 "intPDHCGBoundObjRescaling" , "intPDHCGConePreserving" ,
 "intPDHCGDiagPrecond" , "intPDHCGEvalFreq" , "intPDHCGOptNorm" ,
 "intPDHCGNonDiagQuadMode" , "intPDHCGInnerIterLimit" ,
 "intPDHCGSVMaxIter" };

static const std::array< std::string , 9 > PDHCG_dbl_pars_str = {
 "dblPDHCGEpsInfeas" , "dblPDHCGPockChambolleAlpha" , "dblPDHCGReflection" ,
 "dblPDHCGInnerInitTol" , "dblPDHCGInnerMinTol" , "dblPDHCGSVTol" ,
 "dblPDHCGArtificialRestart" , "dblPDHCGSufficientRestart" ,
 "dblPDHCGNecessaryRestart" };

static const std::array< std::string , 1 > PDHCG_str_pars_str = {
 "strPDHCGDevice" };

// the parameters of PDHCG, which give the defaults of the parameters but
// those below

static const pdhg_parameters_t PDHCG_dflt = [] {
 pdhg_parameters_t p;
 set_default_parameters( &p );
 return( p );
 }();

// the default of dblFAccSol and of dblRelAcc, tighter than the 1e-4 of
// PDHCG, which leaves errors of that order in the solution: its criteria
// being relative only, 1e-6 still leaves absolute errors above 1e-7 on the
// multipliers of small problems

static constexpr double PDHCG_dflt_eps = 1e-8;

// the default of strPDHCGDevice

static const std::string PDHCG_dflt_device = "auto";

// a side or a bound at least this large in absolute value is infinite, as
// PDHCG takes it

static constexpr double PDHCG_INFTY = 1e30;

// the status of a solve whose problem PDHCG has not accepted, or that has
// not ended with a result

static constexpr int PDHCG_failed = -2;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// \p v as a side or a bound of PDHCG, an infinite one being HUGE_VAL

static double pdhcg_side( double v )
{
 if( v >= PDHCG_INFTY )
  return( HUGE_VAL );
 if( v <= - PDHCG_INFTY )
  return( - HUGE_VAL );
 return( v );
 }

/*--------------------------------------------------------------------------*/
/// the triplets \p t ( row , column , value ) as CSR with \p nr rows
/** The triplets with the same row and column are summed, and the zeros are
 * left out; \p t is sorted. */

static void triplets_to_csr( std::vector< std::tuple< int , int , double > >
			     & t , int nr , std::vector< int > & beg ,
			     std::vector< int > & ind ,
			     std::vector< double > & val )
{
 std::sort( t.begin() , t.end() ,
	    []( const auto & a , const auto & b ) {
	     return( std::tie( std::get< 0 >( a ) , std::get< 1 >( a ) ) <
		     std::tie( std::get< 0 >( b ) , std::get< 1 >( b ) ) );
	     } );

 beg.assign( nr + 1 , 0 );
 ind.clear();
 val.clear();
 for( std::size_t k = 0 ; k < t.size() ; ) {
  const auto [ r , c , v0 ] = t[ k ];
  double v = v0;
  while( ( ++k < t.size() ) && ( std::get< 0 >( t[ k ] ) == r ) &&
	 ( std::get< 1 >( t[ k ] ) == c ) )
   v += std::get< 2 >( t[ k ] );
  if( v != 0 ) {
   ind.push_back( c );
   val.push_back( v );
   ++beg[ r + 1 ];
   }
  }
 for( int i = 0 ; i < nr ; ++i )
  beg[ i + 1 ] += beg[ i ];
 }

/*--------------------------------------------------------------------------*/
/// a matrix descriptor of PDHCG for the CSR \p beg , \p ind , \p val

static matrix_desc_t csr_desc( int m , int n , const std::vector< int > & beg ,
			       const std::vector< int > & ind ,
			       const std::vector< double > & val )
{
 matrix_desc_t d{};
 d.m = m;
 d.n = n;
 d.fmt = matrix_csr;
 d.zero_tolerance = 0;
 d.data.csr.nnz = val.size();
 d.data.csr.row_ptr = beg.data();
 d.data.csr.col_ind = ind.empty() ? nullptr : ind.data();
 d.data.csr.vals = val.empty() ? nullptr : val.data();
 return( d );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- FACTORY MANAGEMENT -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( PDHCGMILPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

PDHCGMILPSolver::PDHCGMILPSolver( void )
 : MILPRelaxationSolver() , d_device( PDHCG_dflt_device )
{
 d_params = PDHCG_dflt;
 d_params.verbose = 0;
 d_params.presolve = false;
 d_params.num_threads =
  MILPRelaxationSolver::get_dflt_int_par( intMaxThread );
 d_params.termination_criteria.iteration_limit =
  MILPRelaxationSolver::get_dflt_int_par( intMaxIter );
 d_params.termination_criteria.eps_feasible_relative = PDHCG_dflt_eps;
 d_params.termination_criteria.eps_optimal_relative = PDHCG_dflt_eps;
 }

/*--------------------------------------------------------------------------*/

PDHCGMILPSolver::~PDHCGMILPSolver()
{
 free_problem();
 }

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( what );

 // the last solution is kept while the problem is loaded again, for the
 // warm start
 if( ! d_reloading ) {
  d_x.clear();
  d_y.clear();
  }
 free_problem();
 d_n = d_m = d_p = 0;
 d_row_pos.clear();
 d_cones.clear();
 d_cslot.clear();
 d_csrc.clear();
 d_status = -1;
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::load_problem( void )
{
 // the layout of the previous problem, to move its solution to the new one
 const auto prev_row_pos = d_row_pos;
 const auto prev_cslot = d_cslot;
 const int prev_n = d_n;
 const int prev_m = d_m;
 const int prev_p = d_p;
 const double prev_sign = d_sign;

 d_reloading = true;
 try {
  MILPSolver::load_problem();
  }
 catch( ... ) {
  d_reloading = false;
  throw;
  }
 d_reloading = false;

 if( numquadrows > 0 )
  refuse( quad_rows_refusal() );

 if( ( int_vars > 0 ) && ( relax_int_vars == 0 ) )
  refuse( "PDHCGMILPSolver::load_problem: integer "
	  "variables are only supported if relaxed "
	  "(intRelaxIntVars)" );

 make_data();

 // the solution of the previous problem, if any, moved to the columns,
 // rows and cones that are still there [see previous_column_index()], the
 // new ones at 0, so that it is the warm start of the next solve also if
 // columns or rows have been added or removed; the multipliers of the
 // cones are kept only if the cones are the same
 if( ( prev_n > 0 ) && ( d_x.size() == std::size_t( prev_n ) ) &&
     ( d_y.size() == std::size_t( prev_m + prev_p ) ) &&
     ( prev_row_pos.size() == std::size_t( previous_sizes().second ) ) ) {
  std::vector< double > x( d_n , 0 ) , y( d_m + d_p , 0 );
  for( int j = 0 ; j < d_n ; ++j )
   if( const int pj = previous_column_index( j ) ; pj >= 0 )
    x[ j ] = d_x[ pj ];
  for( int i = 0 ; i < numrows ; ++i )
   if( const int pi = previous_row_index( i ) ; pi >= 0 )
    if( ( d_row_pos[ i ] >= 0 ) && ( prev_row_pos[ pi ] >= 0 ) )
     y[ d_row_pos[ i ] ] = d_y[ prev_row_pos[ pi ] ];
  if( ( prev_p == d_p ) && ( prev_cslot == d_cslot ) )
   std::copy( d_y.begin() + prev_m , d_y.end() , y.begin() + d_m );
  // a new sense gives the multipliers the other sign
  if( d_sign != prev_sign )
   for( auto & v : y )
    v = - v;
  d_x = std::move( x );
  d_y = std::move( y );
  }
 else
  if( ( d_x.size() != std::size_t( d_n ) ) ||
      ( d_y.size() != std::size_t( d_m + d_p ) ) ) {
   d_x.clear();
   d_y.clear();
   }

 d_status = -1;
 f_changed = 0;

 }  // end( PDHCGMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

bool PDHCGMILPSolver::supports_cone( const ConeConstraint & c ) const
{
 switch( c.get_cone_kind() ) {
  case( ConeConstraint::eSOCone ):
  case( ConeConstraint::eRotatedSOCone ):
  case( ConeConstraint::eExpCone ):       return( true );
  case( ConeConstraint::ePowerCone ):     return( c.get_dimension() == 3 );
  default:                                return( false );
  }
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::make_data( void )
{
 const int n = numcols;
 d_n = n;
 d_sign = ( objsense == -1 ) ? -1 : 1;  // PDHCG minimizes

 // the objective: c' x + sum_j q_j x_j^2 + sum_k ndq_k x_i x_j is
 // 1/2 x' Q x + c' x with Q_jj = 2 q_j and Q_ij = Q_ji = ndq_k, of which
 // PDHCG takes the whole matrix
 make_c();

 std::vector< std::tuple< int , int , double > > t;
 for( int j = 0 ; j < n ; ++j )
  if( q_objective[ j ] != 0 )
   t.emplace_back( j , j , d_sign * 2 * q_objective[ j ] );
 for( std::size_t k = 0 ; k < ndq_objective.size() ; ++k ) {
  const int i = ndq_rowind[ k ];
  const int j = ndq_colind[ k ];
  const double v = d_sign * ndq_objective[ k ];
  if( i == j )
   t.emplace_back( i , i , 2 * v );
  else {
   t.emplace_back( i , j , v );
   t.emplace_back( j , i , v );
   }
  }
 triplets_to_csr( t , n , d_Qp , d_Qi , d_Qx );

 // the sides of the rows and the bounds of the variables
 make_sides( d_row_pos , d_cl , d_cu , d_xl , d_xu );
 d_m = d_cl.size();

 // A, by rows, from the columns of MILPSolver
 t.clear();
 for( int j = 0 ; j < n ; ++j )
  for( int k = matbeg[ j ] ; k < matbeg[ j ] + matcnt[ j ] ; ++k )
   if( d_row_pos[ matind[ k ] ] >= 0 )
    t.emplace_back( d_row_pos[ matind[ k ] ] , j , matval[ k ] );
 triplets_to_csr( t , d_m , d_Ap , d_Ai , d_Ax );

 make_cones();

 d_changed = true;
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::make_c( void )
{
 d_c.resize( d_n );
 for( int j = 0 ; j < d_n ; ++j )
  d_c[ j ] = d_sign * objective[ j ];
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::make_sides( std::vector< int > & row_pos ,
				  std::vector< double > & cl ,
				  std::vector< double > & cu ,
				  std::vector< double > & xl ,
				  std::vector< double > & xu ) const
{
 // the rows with no finite side are left out, all the others are rows of A
 row_pos.resize( numrows );
 cl.clear();
 cu.clear();
 for( int i = 0 ; i < numrows ; ++i ) {
  double lo , hi;
  row_sides( i , lo , hi );
  lo = pdhcg_side( lo );
  hi = pdhcg_side( hi );
  if( std::isinf( lo ) && std::isinf( hi ) && ( lo < hi ) )
   row_pos[ i ] = -1;
  else {
   row_pos[ i ] = cl.size();
   cl.push_back( lo );
   cu.push_back( hi );
   }
  }

 xl.resize( numcols );
 xu.resize( numcols );
 for( int j = 0 ; j < numcols ; ++j ) {
  xl[ j ] = pdhcg_side( lb[ j ] );
  xu[ j ] = pdhcg_side( ub[ j ] );
  }
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::make_cones( void )
{
 d_cones.clear();
 d_cslot.clear();
 d_csrc.clear();

 // the rows of F of a cone are those of F x + g of its ConeConstraint in
 // the order of PDHCG: ( w , t ) for the second-order cone, a zero w
 // making the cone t >= 0 of dimension 1 one of PDHCG, ( w , u , v ) for
 // the rotated one, whose factor 2 PDHCG has as well, ( r , s , t ) for
 // the exponential one and the same order for the power one
 std::vector< std::tuple< int , int , double > > t;
 std::vector< int > beg , ind , src;
 std::vector< double > val , g;
 d_g.clear();
 for( int slot = 0 ; slot < int( v_cone.size() ) ; ++slot ) {
  const auto c = v_cone[ slot ];
  if( ( ! c ) || c->is_relaxed() )
   continue;
  const int k = c->get_dimension();
  cone_map( slot , beg , ind , val , g );

  cone_spec_t spec{};
  spec.start_idx = d_csrc.size();
  spec.v_dim = 1;
  spec.power_alpha = 0;
  spec.is_fixed = nullptr;
  src.clear();
  switch( c->get_cone_kind() ) {
   case( ConeConstraint::eSOCone ):
    spec.type = CONE_STANDARD_SOC;
    spec.v_dim = std::max( k - 2 , 0 );
    for( int r = 1 ; r < k ; ++r )
     src.push_back( r );
    if( k == 1 )
     src.push_back( -1 );
    src.push_back( 0 );
    break;
   case( ConeConstraint::eRotatedSOCone ):
    spec.type = CONE_ROTATED_SOC;
    spec.v_dim = k - 2;
    for( int r = 2 ; r < k ; ++r )
     src.push_back( r );
    src.push_back( 0 );
    src.push_back( 1 );
    break;
   case( ConeConstraint::eExpCone ):
    spec.type = CONE_EXPONENTIAL;
    src = { 2 , 1 , 0 };
    break;
   default:  // the power cone of dimension 3
    spec.type = CONE_POWER;
    spec.power_alpha =
     static_cast< const PowerConeConstraint * >( c )->get_alpha();
    src = { 0 , 1 , 2 };
   }

  for( const int r : src ) {
   const int row = d_csrc.size();
   if( r >= 0 )
    for( int q = beg[ r ] ; q < beg[ r + 1 ] ; ++q )
     t.emplace_back( row , ind[ q ] , val[ q ] );
   d_g.push_back( r >= 0 ? g[ r ] : 0 );
   d_csrc.push_back( r );
   }
  d_cones.push_back( spec );
  d_cslot.push_back( slot );
  }

 d_p = d_csrc.size();
 triplets_to_csr( t , d_p , d_Fp , d_Fi , d_Fx );
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::write_cone_duals( double s )
{
 // the relaxed ones were not given to PDHCG
 for( auto c : v_cone )
  if( c && c->is_relaxed() )
   if( auto vc = memo_cast< VectorConeConstraint * >( c ) )
    vc->set_dual( nullptr );

 // PDHCG has L = f( x ) - z' ( F x + g ), z in the dual cone, for the
 // problem it minimizes: a = z, permuted back, and the dual of the
 // ConeConstraint is - a for a minimization and a for a maximization
 std::vector< double > a;
 for( std::size_t i = 0 ; i < d_cslot.size() ; ++i ) {
  auto c = memo_cast< VectorConeConstraint * >( v_cone[ d_cslot[ i ] ] );
  if( ! c )
   continue;
  a.assign( c->get_dimension() , 0 );
  const int r0 = d_cones[ i ].start_idx;
  const int r1 = ( i + 1 < d_cones.size() ) ? d_cones[ i + 1 ].start_idx
                                            : d_p;
  for( int r = r0 ; r < r1 ; ++r )
   if( d_csrc[ r ] >= 0 )
    a[ d_csrc[ r ] ] = - s * d_y[ d_m + r ];
  c->set_dual( a );
  }
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::update_data( void )
{
 // a new sense changes Q as well, new sides that change which rows are in
 // A change A: the data are made again
 if( f_changed & kSense ) {
  // the multipliers of the previous problem have the other sign
  for( auto & y : d_y )
   y = - y;
  make_data();
  return;
  }

 if( f_changed & ( kBounds | kSides ) ) {
  std::vector< int > row_pos;
  std::vector< double > cl , cu , xl , xu;
  make_sides( row_pos , cl , cu , xl , xu );
  if( row_pos != d_row_pos ) {
   // the rows of A are others, and so are their multipliers
   d_y.clear();
   make_data();
   return;
   }
  d_cl = std::move( cl );
  d_cu = std::move( cu );
  d_xl = std::move( xl );
  d_xu = std::move( xu );
  }

 if( f_changed & kObj )
  make_c();

 d_changed = true;
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::free_problem( void )
{
 if( d_prob ) {
  qp_problem_free( d_prob );
  d_prob = nullptr;
  }
 d_changed = true;
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE MODEL -----------------------*/
/*--------------------------------------------------------------------------*/

int PDHCGMILPSolver::guts_of_compute( void )
{
 // the data changed in place since the last solve [see updates_in_place()]
 if( f_changed ) {
  update_data();
  f_changed = 0;
  }

 d_fval = 0;

 // a problem with no variables and no cones, or with crossing sides of a
 // row or bounds of a variable, is solved here
 bool feas = true;
 for( int i = 0 ; i < d_m ; ++i )
  feas &= ( d_cl[ i ] <= d_cu[ i ] );
 for( int j = 0 ; j < d_n ; ++j )
  feas &= ( d_xl[ j ] <= d_xu[ j ] );
 const bool empty = ( d_n == 0 ) && ( d_p == 0 );
 if( empty ) {
  for( int i = 0 ; i < d_m ; ++i )
   feas &= ( d_cl[ i ] <= 0 ) && ( d_cu[ i ] >= 0 );
  if( feas ) {
   d_x.clear();
   d_rc.clear();
   d_y.assign( d_m , 0 );
   }
  }
 if( empty || ( ! feas ) ) {
  d_status = feas ? TERMINATION_REASON_OPTIMAL
                  : TERMINATION_REASON_PRIMAL_INFEASIBLE;
  return( sol_status = decode_status() );
  }

 // a negative diagonal entry of Q makes the objective nonconvex, on which
 // PDHCG would run until its limits
 for( int i = 0 ; i < d_n ; ++i )
  for( int k = d_Qp[ i ] ; k < d_Qp[ i + 1 ] ; ++k )
   if( ( d_Qi[ k ] == i ) && ( d_Qx[ k ] < 0 ) ) {
    if( f_log )
     *f_log << "PDHCGMILPSolver::guts_of_compute: nonconvex objective"
	    << std::endl;
    d_status = PDHCG_failed;
    return( sol_status = decode_status() );
    }

 // the parameters that may change between two solves, the time limit
 // being what is left of dblMaxTime, the limit of the whole compute() [see
 // MILPSolver::time_left()]
 d_params.verbose = std::max( log_verbosity , 0 );
 d_params.termination_criteria.time_sec_limit =
  ( d_max_time < Inf< double >() ) ?
  std::max( time_left( d_max_time ) , std::numeric_limits< double >::min() ) :
  HUGE_VAL;
 d_params.device = d_device.c_str();
 char msg[ 256 ];
 if( pdhcg_validate_parameters( & d_params , msg , sizeof( msg ) ) != 0 ) {
  if( f_log )
   *f_log << "PDHCGMILPSolver::guts_of_compute: " << msg << std::endl;
  d_status = PDHCG_failed;
  return( sol_status = decode_status() );
  }

 // the problem of PDHCG, made again if the data have changed
 if( d_changed || ( ! d_prob ) ) {
  if( d_prob )
   qp_problem_free( d_prob );
  const auto Q = csr_desc( d_n , d_n , d_Qp , d_Qi , d_Qx );
  const auto A = csr_desc( d_m , d_n , d_Ap , d_Ai , d_Ax );
  const auto F = csr_desc( d_p , d_n , d_Fp , d_Fi , d_Fx );
  d_prob = timed( ePhaseSetup , [ & ] {
   return( create_qp_problem( d_c.data() , d_Qx.empty() ? nullptr : & Q ,
			      nullptr , nullptr , & A , d_cl.data() ,
			      d_cu.data() , d_xl.data() , d_xu.data() ,
			      nullptr , 0 , nullptr ,
			      d_p > 0 ? & F : nullptr ,
			      d_p > 0 ? d_g.data() : nullptr ,
			      d_cones.size() ,
			      d_cones.empty() ? nullptr :
			      d_cones.data() ) ); } );
  if( ! d_prob ) {
   d_status = PDHCG_failed;
   return( sol_status = decode_status() );
   }
  d_changed = false;
  }

 // the start: the solution of the previous solve, if of the same size,
 // otherwise zero
 const bool ws = d_warm_start && ( d_x.size() == std::size_t( d_n ) ) &&
                 ( d_y.size() == std::size_t( d_m + d_p ) );
 if( ws )
  set_start_values( d_prob , d_x.data() , d_y.data() );
 else
  set_start_values( d_prob , nullptr , nullptr );

 pdhcg_result_t * res = timed( ePhaseSolve , [ this ] {
  return( solve_qp_problem( d_prob , & d_params ) ); } );
 if( ! res ) {
  d_status = PDHCG_failed;
  return( sol_status = decode_status() );
  }

 d_status = res->termination_reason;
 elapsed_iter += long( res->total_count );

 // the value is computed here, from the solution, rather than taken from
 // PDHCG
 if( has_solution() && res->primal_solution && res->dual_solution &&
     res->reduced_cost ) {
  d_x.assign( res->primal_solution , res->primal_solution + d_n );
  // x is projected on the bounds, so that a fixed variable gets exactly
  // its value
  for( int j = 0 ; j < d_n ; ++j )
   d_x[ j ] = std::clamp( d_x[ j ] , d_xl[ j ] , d_xu[ j ] );
  d_y.assign( res->dual_solution , res->dual_solution + d_m + d_p );
  d_rc.assign( res->reduced_cost , res->reduced_cost + d_n );
  for( int i = 0 ; i < d_n ; ++i ) {
   d_fval += d_c[ i ] * d_x[ i ];
   for( int k = d_Qp[ i ] ; k < d_Qp[ i + 1 ] ; ++k )
    d_fval += 0.5 * d_Qx[ k ] * d_x[ i ] * d_x[ d_Qi[ k ] ];
   }
  }
 else
  if( has_solution() )
   d_status = PDHCG_failed;

 pdhcg_result_free( res );

 return( sol_status = decode_status() );

 }  // end( PDHCGMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

int PDHCGMILPSolver::decode_status( void ) const
{
 switch( d_status ) {
  case( TERMINATION_REASON_OPTIMAL ):           return( kOK );
  case( TERMINATION_REASON_PRIMAL_INFEASIBLE ): return( kInfeasible );
  case( TERMINATION_REASON_DUAL_INFEASIBLE ):   return( kUnbounded );
  case( TERMINATION_REASON_TIME_LIMIT ):        return( kStopTime );
  case( TERMINATION_REASON_ITERATION_LIMIT ):   return( kStopIter );
  default:                                      return( kError );
  }
 }

/*--------------------------------------------------------------------------*/

bool PDHCGMILPSolver::solved( void ) const
{
 return( d_status == TERMINATION_REASON_OPTIMAL );
 }

/*--------------------------------------------------------------------------*/

bool PDHCGMILPSolver::has_solution( void ) const
{
 return( ( d_status == TERMINATION_REASON_OPTIMAL ) ||
	 ( d_status == TERMINATION_REASON_TIME_LIMIT ) ||
	 ( d_status == TERMINATION_REASON_ITERATION_LIMIT ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

Solver::OFValue PDHCGMILPSolver::get_lb( void )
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

Solver::OFValue PDHCGMILPSolver::get_ub( void )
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

bool PDHCGMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( has_solution() );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue PDHCGMILPSolver::get_var_value( void )
{
 if( has_solution() )
  return( d_sign * d_fval + constant_value );

 return( objsense == -1 ? get_lb() : get_ub() );
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! has_solution() )
  throw( std::logic_error( "PDHCGMILPSolver::get_var_solution: "
			   "no solution available" ) );

 MILPSolver::write_var_solution( d_x , solc );
 }

/*--------------------------------------------------------------------------*/

bool PDHCGMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( has_solution() );
 }

/*--------------------------------------------------------------------------*/

bool PDHCGMILPSolver::is_dual_feasible( void )
{
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! has_solution() )
  throw( std::logic_error( "PDHCGMILPSolver::get_dual_solution: "
			   "no solution available" ) );

 // PDHCG has L = f( x ) - y' A x - p_B( - y ), hence Q x + c - A' y - r = 0
 // with r the reduced costs, y > 0 on an active lower side and y < 0 on an
 // active upper one, for the problem it minimizes: the multipliers of the
 // problem of the Block are y for a minimization and - y for a
 // maximization, whose Objective PDHCG has been given negated, and so are
 // the reduced costs; that of a row left out is zero
 std::vector< double > pi( d_row_pos.size() , 0 );
 for( std::size_t i = 0 ; i < d_row_pos.size() ; ++i )
  if( d_row_pos[ i ] >= 0 )
   pi[ i ] = d_sign * d_y[ d_row_pos[ i ] ];

 std::vector< double > rc( d_n , 0 );
 for( int j = 0 ; j < d_n ; ++j )
  rc[ j ] = d_sign * d_rc[ j ];

 MILPSolver::write_dual_solution( pi , rc , solc );
 write_cone_duals( d_sign );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::set_par( idx_type par , int value )
{
 auto & p = d_params;
 switch( par ) {
  case( intMaxIter ):
   p.termination_criteria.iteration_limit = std::max( value , 0 );
   return;
  case( intMaxThread ):     p.num_threads = std::max( value , 0 ); return;
  case( intLogVerb ):       log_verbosity = value;                 return;
  case( intPDHCGWarmStart ): d_warm_start = bool( value );         return;
  case( intPDHCGRuizIter ):
   p.l_inf_ruiz_iterations = std::max( value , 0 );
   return;
  case( intPDHCGCurtisReidIter ):
   p.curtis_reid_iterations = std::max( value , 0 );
   return;
  case( intPDHCGBoundObjRescaling ):
   p.bound_objective_rescaling = bool( value );
   return;
  case( intPDHCGConePreserving ):
   p.use_cone_preserving_scaling = bool( value );
   return;
  case( intPDHCGDiagPrecond ): p.diag_jacobi_precond = bool( value ); return;
  case( intPDHCGEvalFreq ):
   p.termination_evaluation_frequency = std::max( value , 1 );
   return;
  case( intPDHCGOptNorm ):
   p.optimality_norm = value ? NORM_TYPE_L_INF : NORM_TYPE_L2;
   return;
  case( intPDHCGNonDiagQuadMode ):
   p.non_diagonal_quadratic_mode = value ? NON_DIAGONAL_QUADRATIC_LINEARIZED
                                         : NON_DIAGONAL_QUADRATIC_INNER;
   return;
  case( intPDHCGInnerIterLimit ):
   p.inner_solver_parameters.iteration_limit = std::max( value , 1 );
   return;
  case( intPDHCGSVMaxIter ): p.sv_max_iter = std::max( value , 1 ); return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::set_par( idx_type par , double value )
{
 // a value out of the range that PDHCG takes is refused here, rather than
 // at each compute(); the two bounds that tie two parameters together
 // (dblPDHCGInnerMinTol <= dblPDHCGInnerInitTol, dblPDHCGSufficientRestart
 // <= dblPDHCGNecessaryRestart) are checked by compute(), since they
 // depend on the order in which the two are set
 const auto check = [ & ]( bool ok , const char * range ) {
  if( ! ( std::isfinite( value ) && ok ) )
   throw( std::invalid_argument( "PDHCGMILPSolver::set_par: " +
				 dbl_par_idx2str( par ) + " must be " +
				 range ) );
  };

 auto & p = d_params;
 switch( par ) {
  case( dblMaxTime ): d_max_time = std::max( value , 0.0 ); return;
  case( dblFAccSol ):
   check( value > 0 , "positive" );
   p.termination_criteria.eps_feasible_relative = value;
   return;
  case( dblRelAcc ):
   check( value > 0 , "positive" );
   p.termination_criteria.eps_optimal_relative = value;
   return;
  case( dblPDHCGEpsInfeas ):
   check( value >= 0 , "nonnegative" );
   p.termination_criteria.eps_infeasible = value;
   return;
  case( dblPDHCGPockChambolleAlpha ):
   check( value <= 2 , "at most 2 (negative for none)" );
   p.has_pock_chambolle_alpha = ( value >= 0 );
   if( value >= 0 )
    p.pock_chambolle_alpha = value;
   return;
  case( dblPDHCGReflection ):
   check( ( value > 0 ) && ( value < 2 ) , "in (0, 2)" );
   p.reflection_coefficient = value;
   return;
  case( dblPDHCGInnerInitTol ):
   check( value > 0 , "positive" );
   p.inner_solver_parameters.initial_tolerance = value;
   return;
  case( dblPDHCGInnerMinTol ):
   check( value > 0 , "positive" );
   p.inner_solver_parameters.min_tolerance = value;
   return;
  case( dblPDHCGSVTol ):
   check( value > 0 , "positive" );
   p.sv_tol = value;
   return;
  case( dblPDHCGArtificialRestart ):
   check( value > 0 , "positive" );
   p.restart_params.artificial_restart_threshold = value;
   return;
  case( dblPDHCGSufficientRestart ):
   check( ( value > 0 ) && ( value <= 1 ) , "in (0, 1]" );
   p.restart_params.sufficient_reduction_for_restart = value;
   return;
  case( dblPDHCGNecessaryRestart ):
   check( ( value > 0 ) && ( value <= 1 ) , "in (0, 1]" );
   p.restart_params.necessary_reduction_for_restart = value;
   return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void PDHCGMILPSolver::set_par( idx_type par , std::string && value )
{
 if( par == strPDHCGDevice ) {
  d_device = std::move( value );
  return;
  }

 MILPRelaxationSolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

int PDHCGMILPSolver::get_dflt_int_par( idx_type par ) const
{
 const auto & p = PDHCG_dflt;
 switch( par ) {
  case( intPDHCGWarmStart ):         return( 1 );
  case( intPDHCGRuizIter ):          return( p.l_inf_ruiz_iterations );
  case( intPDHCGCurtisReidIter ):    return( p.curtis_reid_iterations );
  case( intPDHCGBoundObjRescaling ): return( p.bound_objective_rescaling );
  case( intPDHCGConePreserving ):
   return( p.use_cone_preserving_scaling );
  case( intPDHCGDiagPrecond ):       return( p.diag_jacobi_precond );
  case( intPDHCGEvalFreq ):
   return( p.termination_evaluation_frequency );
  case( intPDHCGOptNorm ):
   return( p.optimality_norm == NORM_TYPE_L_INF );
  case( intPDHCGNonDiagQuadMode ):
   return( p.non_diagonal_quadratic_mode ==
	   NON_DIAGONAL_QUADRATIC_LINEARIZED );
  case( intPDHCGInnerIterLimit ):
   return( p.inner_solver_parameters.iteration_limit );
  case( intPDHCGSVMaxIter ):         return( p.sv_max_iter );
  }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double PDHCGMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 const auto & p = PDHCG_dflt;
 switch( par ) {
  case( dblFAccSol ):                 return( PDHCG_dflt_eps );
  case( dblRelAcc ):                  return( PDHCG_dflt_eps );
  case( dblPDHCGEpsInfeas ):
   return( p.termination_criteria.eps_infeasible );
  case( dblPDHCGPockChambolleAlpha ):
   return( p.has_pock_chambolle_alpha ? p.pock_chambolle_alpha : -1 );
  case( dblPDHCGReflection ):         return( p.reflection_coefficient );
  case( dblPDHCGInnerInitTol ):
   return( p.inner_solver_parameters.initial_tolerance );
  case( dblPDHCGInnerMinTol ):
   return( p.inner_solver_parameters.min_tolerance );
  case( dblPDHCGSVTol ):              return( p.sv_tol );
  case( dblPDHCGArtificialRestart ):
   return( p.restart_params.artificial_restart_threshold );
  case( dblPDHCGSufficientRestart ):
   return( p.restart_params.sufficient_reduction_for_restart );
  case( dblPDHCGNecessaryRestart ):
   return( p.restart_params.necessary_reduction_for_restart );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PDHCGMILPSolver::get_dflt_str_par( idx_type par ) const
{
 if( par == strPDHCGDevice )
  return( PDHCG_dflt_device );

 return( MILPRelaxationSolver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int PDHCGMILPSolver::get_int_par( idx_type par ) const
{
 const auto & p = d_params;
 switch( par ) {
  case( intMaxIter ):   return( p.termination_criteria.iteration_limit );
  case( intMaxThread ): return( p.num_threads );
  case( intLogVerb ):   return( log_verbosity );
  case( intPDHCGWarmStart ):         return( d_warm_start );
  case( intPDHCGRuizIter ):          return( p.l_inf_ruiz_iterations );
  case( intPDHCGCurtisReidIter ):    return( p.curtis_reid_iterations );
  case( intPDHCGBoundObjRescaling ): return( p.bound_objective_rescaling );
  case( intPDHCGConePreserving ):
   return( p.use_cone_preserving_scaling );
  case( intPDHCGDiagPrecond ):       return( p.diag_jacobi_precond );
  case( intPDHCGEvalFreq ):
   return( p.termination_evaluation_frequency );
  case( intPDHCGOptNorm ):
   return( p.optimality_norm == NORM_TYPE_L_INF );
  case( intPDHCGNonDiagQuadMode ):
   return( p.non_diagonal_quadratic_mode ==
	   NON_DIAGONAL_QUADRATIC_LINEARIZED );
  case( intPDHCGInnerIterLimit ):
   return( p.inner_solver_parameters.iteration_limit );
  case( intPDHCGSVMaxIter ):         return( p.sv_max_iter );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double PDHCGMILPSolver::get_dbl_par( idx_type par ) const
{
 const auto & p = d_params;
 switch( par ) {
  case( dblMaxTime ): return( d_max_time );
  case( dblFAccSol ):
   return( p.termination_criteria.eps_feasible_relative );
  case( dblRelAcc ):
   return( p.termination_criteria.eps_optimal_relative );
  case( dblPDHCGEpsInfeas ):
   return( p.termination_criteria.eps_infeasible );
  case( dblPDHCGPockChambolleAlpha ):
   return( p.has_pock_chambolle_alpha ? p.pock_chambolle_alpha : -1 );
  case( dblPDHCGReflection ):         return( p.reflection_coefficient );
  case( dblPDHCGInnerInitTol ):
   return( p.inner_solver_parameters.initial_tolerance );
  case( dblPDHCGInnerMinTol ):
   return( p.inner_solver_parameters.min_tolerance );
  case( dblPDHCGSVTol ):              return( p.sv_tol );
  case( dblPDHCGArtificialRestart ):
   return( p.restart_params.artificial_restart_threshold );
  case( dblPDHCGSufficientRestart ):
   return( p.restart_params.sufficient_reduction_for_restart );
  case( dblPDHCGNecessaryRestart ):
   return( p.restart_params.necessary_reduction_for_restart );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PDHCGMILPSolver::get_str_par( idx_type par ) const
{
 if( par == strPDHCGDevice )
  return( d_device );

 return( MILPRelaxationSolver::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PDHCGMILPSolver::int_par_str2idx( const std::string & name )
 const
{
 auto it = std::find( PDHCG_int_pars_str.begin() ,
		      PDHCG_int_pars_str.end() , name );
 if( it != PDHCG_int_pars_str.end() )
  return( intLastAlgParMRS + ( it - PDHCG_int_pars_str.begin() ) );

 return( MILPRelaxationSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PDHCGMILPSolver::int_par_idx2str( idx_type idx ) const
{
 if( ( idx >= intLastAlgParMRS ) && ( idx < intLastAlgParPDHCG ) )
  return( PDHCG_int_pars_str[ idx - intLastAlgParMRS ] );

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PDHCGMILPSolver::dbl_par_str2idx( const std::string & name )
 const
{
 auto it = std::find( PDHCG_dbl_pars_str.begin() ,
		      PDHCG_dbl_pars_str.end() , name );
 if( it != PDHCG_dbl_pars_str.end() )
  return( dblLastAlgParMRS + ( it - PDHCG_dbl_pars_str.begin() ) );

 return( MILPRelaxationSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PDHCGMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 if( ( idx >= dblLastAlgParMRS ) && ( idx < dblLastAlgParPDHCG ) )
  return( PDHCG_dbl_pars_str[ idx - dblLastAlgParMRS ] );

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type PDHCGMILPSolver::str_par_str2idx( const std::string & name )
 const
{
 auto it = std::find( PDHCG_str_pars_str.begin() ,
		      PDHCG_str_pars_str.end() , name );
 if( it != PDHCG_str_pars_str.end() )
  return( strLastAlgParMRS + ( it - PDHCG_str_pars_str.begin() ) );

 return( MILPRelaxationSolver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PDHCGMILPSolver::str_par_idx2str( idx_type idx ) const
{
 if( ( idx >= strLastAlgParMRS ) && ( idx < strLastAlgParPDHCG ) )
  return( PDHCG_str_pars_str[ idx - strLastAlgParMRS ] );

 return( MILPRelaxationSolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File PDHCGMILPSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
