/*--------------------------------------------------------------------------*/
/*----------------------- File FASTQPAMILPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the FASTQPAMILPSolver class, which implements the
 * MILPSolver interface for convex Mixed-Integer Quadratic Programs
 * with linear constraints by a depth-first branch-and-bound whose nodes are
 * bounded by the dual of their continuous relaxation, solved by the
 * feasible active-set method FAST-QPA.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli, Antonio Frangioni
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

#include "FASTQPAMILPSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static const std::array< std::string , 7 > FQ_int_pars_str = {
 "intFQWarmStart" , "intFQEarlyPrune" , "intFQIntBoundsAsRows" ,
 "intFQMaxQPIter" ,
 "intFQPostSolve" , "intFQProx" , "intFQMaxProxIter"
 };

static const std::array< std::string , 10 > FQ_dbl_pars_str = {
 "dblFQOptTol" , "dblFQPostOptTol" , "dblFQEpsFactor" , "dblFQDelta" ,
 "dblFQGamma" ,  "dblFQEta" ,        "dblFQPDTol" ,     "dblFQProx" ,
 "dblFQProxTol" , "dblFQIntShift"
 };

// a lower bound at least this large is taken as infinite: the dual of the
// node is unbounded, i.e., its relaxation is infeasible

static constexpr double FQ_BIG = 1e20;

// multipliers this large make the dual of a node be checked for a
// certificate of the infeasibility of its relaxation

static constexpr double FQ_LAM_BIG = 1e6;

// how far from an integer the bound of an integer variable can be

static constexpr double FQ_INT_TOL = 1e-9;

// the relative tolerance of the certificate of unboundedness, as that of
// the certificate of infeasibility [see infeasible()]

static constexpr double FQ_REC_TOL = 1e-9;

// the relative change of the displacement of the proximal-point iterations
// under which, for FQ_REC_STEPS iterations, it is checked to be a direction
// of recession, or else one along which the centre can be moved to the
// first row that it makes active [see prox_leaf()]

static constexpr double FQ_REC_SETTLE = 1e-6;

static constexpr int FQ_REC_STEPS = 3;

// the relative rounding of the value of the dual, under which a change of
// it is not seen by the sufficient decrease of the line search

static constexpr double FQ_ROUND = 1e-14;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

// true if v is a finite side or bound in the sense of SMS++

static bool is_finite( double v )
{
 return( ( v < Inf< double >() ) && ( v > -Inf< double >() ) );
 }

/*--------------------------------------------------------------------------*/
// the 2-norm of the projected gradient x - [ x - g ]^+ of min q , x >= 0

static double pg_norm( const double * x , const double * g , int m )
{
 double s = 0;
 for( int i = 0 ; i < m ; ++i ) {
  const double v = std::min( x[ i ] , g[ i ] );
  s += v * v;
  }
 return( std::sqrt( s ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- FACTORY MANAGEMENT -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( FASTQPAMILPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

FASTQPAMILPSolver::FASTQPAMILPSolver( void ) : MILPRelaxationSolver()
{ }

/*--------------------------------------------------------------------------*/

FASTQPAMILPSolver::~FASTQPAMILPSolver() = default;

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( what );
 f_dirty = true;
 f_prep = false;
 f_status = kUnEval;
 f_has_sol = false;
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::load_problem( void )
{
 MILPSolver::load_problem();

 if( numquadrows > 0 )
  refuse( quad_rows_refusal() );

 f_dirty = true;
 f_prep = false;
 f_status = kUnEval;
 f_has_sol = false;
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE MODEL -----------------------*/
/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::convert( void )
{
 const int n = numcols;
 f_n = n;
 f_sign = ( objsense == -1 ) ? -1 : 1;
 f_bad_data = false;

 // the integer variables first, each group in the order of the columns
 f_perm.clear();
 f_perm.reserve( n );
 for( int j = 0 ; j < n ; ++j )
  if( ( std::size_t( j ) < xctype.size() ) && ( xctype[ j ] != 'C' ) )
   f_perm.push_back( j );
 f_n1 = f_perm.size();
 for( int j = 0 ; j < n ; ++j )
  if( ( std::size_t( j ) >= xctype.size() ) || ( xctype[ j ] == 'C' ) )
   f_perm.push_back( j );

 std::vector< int > ip( n );
 for( int k = 0 ; k < n ; ++k )
  ip[ f_perm[ k ] ] = k;

 // the objective: c' x + sum_j q_j x_j^2 + sum_k ndq_k x_i x_j of the Block
 // is x' Q x + c' x with Q_jj = q_j and Q_ij = Q_ji = ndq_k / 2, negated
 // for a maximization
 f_c.assign( n , 0 );
 f_Q.assign( std::size_t( n ) * n , 0 );
 for( int j = 0 ; j < n ; ++j ) {
  const int k = ip[ j ];
  f_c[ k ] = f_sign * objective[ j ];
  if( std::size_t( j ) < q_objective.size() )
   f_Q[ std::size_t( k ) * n + k ] = f_sign * q_objective[ j ];
  }
 for( std::size_t h = 0 ; h < ndq_objective.size() ; ++h ) {
  const int i = ip[ ndq_rowind[ h ] ];
  const int j = ip[ ndq_colind[ h ] ];
  const double v = f_sign * ndq_objective[ h ];
  if( i == j )
   f_Q[ std::size_t( i ) * n + i ] += v;
  else {
   f_Q[ std::size_t( i ) * n + j ] += v / 2;
   f_Q[ std::size_t( j ) * n + i ] += v / 2;
   }
  }

 // the windows of the integer variables
 f_ilo.assign( f_n1 , -Inf< double >() );
 f_ihi.assign( f_n1 , Inf< double >() );
 for( int k = 0 ; k < f_n1 ; ++k ) {
  const int j = f_perm[ k ];
  if( is_finite( lb[ j ] ) )
   f_ilo[ k ] = std::ceil( lb[ j ] - FQ_INT_TOL );
  if( is_finite( ub[ j ] ) )
   f_ihi[ k ] = std::floor( ub[ j ] + FQ_INT_TOL );
  if( f_ilo[ k ] > f_ihi[ k ] )
   f_bad_data = true;
  }

 // the rows of the Block, dense, in the order of the internal columns
 std::vector< double > R( std::size_t( numrows ) * n , 0 );
 for( int j = 0 ; j < n ; ++j )
  for( int h = matbeg[ j ] ; h < matbeg[ j ] + matcnt[ j ] ; ++h )
   R[ std::size_t( matind[ h ] ) * n + ip[ j ] ] += matval[ h ];

 f_A.clear();
 f_b.clear();
 f_rrow.clear();
 f_rsgn.clear();
 f_m = 0;

 // adds the row s a' x <= s rhs of the row i of the Block (-1 for a bound),
 // a being given by the n values at a (or being e_k if a is nullptr); an
 // empty row is only checked
 auto add_row = [ & ]( const double * a , int k , double s , double rhs ,
		       int i ) {
  bool empty = true;
  if( a ) {
   for( int j = 0 ; j < n ; ++j )
    if( a[ j ] != 0 ) {
     empty = false;
     break;
     }
   }
  else
   empty = false;

  if( empty ) {
   if( s * rhs < -f_feas_tol * std::max( 1.0 , std::abs( rhs ) ) )
    f_bad_data = true;
   return;
   }

  const auto pos = f_A.size();
  f_A.resize( pos + n , 0 );
  if( a )
   for( int j = 0 ; j < n ; ++j )
    f_A[ pos + j ] = s * a[ j ];
  else
   f_A[ pos + k ] = s;
  f_b.push_back( s * rhs );
  f_rrow.push_back( i );
  f_rsgn.push_back( s );
  ++f_m;
  };

 for( int i = 0 ; i < numrows ; ++i ) {
  const double * a = R.data() + std::size_t( i ) * n;
  switch( sense[ i ] ) {
   case( 'L' ):
    if( is_finite( rhs[ i ] ) )
     add_row( a , 0 , 1 , rhs[ i ] , i );
    break;
   case( 'G' ):
    if( is_finite( rhs[ i ] ) )
     add_row( a , 0 , -1 , rhs[ i ] , i );
    break;
   case( 'E' ):
    add_row( a , 0 , 1 , rhs[ i ] , i );
    add_row( a , 0 , -1 , rhs[ i ] , i );
    break;
   case( 'R' ): {
    const double lo = rhs[ i ] + std::min( rngval[ i ] , 0.0 );
    const double hi = rhs[ i ] + std::max( rngval[ i ] , 0.0 );
    if( is_finite( hi ) )
     add_row( a , 0 , 1 , hi , i );
    if( is_finite( lo ) )
     add_row( a , 0 , -1 , lo , i );
    break;
    }
   default:
    throw( std::invalid_argument( "FASTQPAMILPSolver::convert: row " +
				  std::to_string( i ) + " has sense " +
				  std::string( 1 , sense[ i ] ) ) );
   }
  }

 // the bounds of the continuous variables, and if so asked of the integer
 // ones (their windows, already rounded)
 for( int k = 0 ; k < n ; ++k ) {
  double l = lb[ f_perm[ k ] ];
  double u = ub[ f_perm[ k ] ];
  if( k < f_n1 ) {
   if( ! f_int_bounds_rows )
    continue;
   l = f_ilo[ k ];
   u = f_ihi[ k ];
   }
  if( is_finite( u ) )
   add_row( nullptr , k , 1 , u , -1 );
  if( is_finite( l ) )
   add_row( nullptr , k , -1 , l , -1 );
  }

 f_bsc.resize( f_m );
 for( int i = 0 ; i < f_m ; ++i )
  f_bsc[ i ] = std::max( 1.0 , std::abs( f_b[ i ] ) );

 }  // end( FASTQPAMILPSolver::convert )

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::regularize( void )
{
 const int n = f_n;
 const int n1 = f_n1;
 const int nc = n - n1;

 f_E.assign( n , 0 );
 f_ctr.assign( n , 0 );
 f_K = 0;
 f_nD = 0;
 f_prox = false;
 f_bound_ok = true;

 double maxd = 0;
 for( int j = 0 ; j < n ; ++j )
  maxd = std::max( maxd , f_Q[ std::size_t( j ) * n + j ] );
 f_qs = std::max( maxd , 1.0 );

 // the bounds of the internal column k
 auto lo = [ & ]( int k ) {
  return( k < n1 ? f_ilo[ k ] : lb[ f_perm[ k ] ] );
  };
 auto hi = [ & ]( int k ) {
  return( k < n1 ? f_ihi[ k ] : ub[ f_perm[ k ] ] );
  };
 auto bounded = [ & ]( int k ) {
  return( is_finite( lo( k ) ) && is_finite( hi( k ) ) );
  };

 // the order of the factorization: the continuous variables, then the
 // integer ones with an infinite bound, then the others, so that a shift
 // of the integer variables goes on the bounded ones
 std::vector< int > ord;
 ord.reserve( n );
 for( int k = n1 ; k < n ; ++k )
  ord.push_back( k );
 for( int k = 0 ; k < n1 ; ++k )
  if( ! bounded( k ) )
   ord.push_back( k );
 for( int k = 0 ; k < n1 ; ++k )
  if( bounded( k ) )
   ord.push_back( k );

 // the Cholesky factorization of Q + E in that order: the position of the
 // first pivot that is not positive, or n; with shift, such a pivot of a
 // bounded integer variable is shifted rather than refused
 std::vector< double > L( std::size_t( n ) * n , 0 );
 auto factor = [ & ]( bool shift ) {
  for( int p = 0 ; p < n ; ++p ) {
   const int j = ord[ p ];
   double * lp = L.data() + std::size_t( p ) * n;
   double d = f_Q[ std::size_t( j ) * n + j ] + f_E[ j ];
   for( int q = 0 ; q < p ; ++q )
    d -= lp[ q ] * lp[ q ];
   if( ( ! ( d > f_pd_tol * maxd ) ) || ( ! ( d > 0 ) ) ) {
    if( ! ( shift && ( j < n1 ) && bounded( j ) ) )
     return( p );
    f_E[ j ] += f_int_shift * f_qs - d;
    d = f_int_shift * f_qs;
    }
   const double ljj = std::sqrt( d );
   lp[ p ] = ljj;
   for( int i = p + 1 ; i < n ; ++i ) {
    double * li = L.data() + std::size_t( i ) * n;
    double v = f_Q[ std::size_t( ord[ i ] ) * n + j ];
    for( int q = 0 ; q < p ; ++q )
     v -= li[ q ] * lp[ q ];
    li[ p ] = v / ljj;
    }
   }
  return( n );
  };

 auto unusable = [ & ]( const char * why ) {
  if( f_log && ( log_verbosity > 0 ) )
   *f_log << "FASTQPAMILPSolver: the quadratic part of the Objective is "
	  << why << std::endl;
  return( false );
  };

 int p = factor( false );
 if( p < n ) {
  if( ! f_fq_prox )
   return( unusable( "not positive definite" ) );

  // a singular block of the continuous variables: the proximal term on all
  // of them, or on the bounded ones if there are integer variables
  if( p < nc )
   for( int k = n1 ; k < n ; ++k )
    if( ( n1 == 0 ) || bounded( k ) ) {
     f_E[ k ] = f_prox_rel * f_qs;
     f_prox = true;
     }

  p = factor( true );
  if( p < nc )
   return( unusable( "singular on unbounded continuous variables" ) );
  if( p < n )
   return( unusable( "singular on unbounded integer variables" ) );

  // the term E_jj ( x_j - l_j ) ( x_j - u_j ) is E_jj x_j^2 - 2 E_jj ctr_j
  // x_j + E_jj l_j u_j, ctr_j being the middle of the bounds, and that of
  // an unbounded variable is E_jj x_j^2
  for( int k = 0 ; k < n ; ++k )
   if( f_E[ k ] > 0 ) {
    if( bounded( k ) ) {
     f_ctr[ k ] = ( lo( k ) + hi( k ) ) / 2;
     f_K += f_E[ k ] * lo( k ) * hi( k );
     }
    else
     f_bound_ok = false;
    }

  // the shifted integer variables first, each group in its order
  std::vector< int > no;
  no.reserve( n );
  for( int k = 0 ; k < n1 ; ++k )
   if( f_E[ k ] > 0 )
    no.push_back( k );
  f_nD = no.size();
  if( f_nD > 0 ) {
   for( int k = 0 ; k < n1 ; ++k )
    if( ! ( f_E[ k ] > 0 ) )
     no.push_back( k );
   for( int k = n1 ; k < n ; ++k )
    no.push_back( k );

   auto permute = [ & ]( auto & v , int len ) {
    const auto w = v;
    for( int k = 0 ; k < len ; ++k )
     v[ k ] = w[ no[ k ] ];
    };
   permute( f_perm , n );
   permute( f_c , n );
   permute( f_E , n );
   permute( f_ctr , n );
   permute( f_ilo , n1 );
   permute( f_ihi , n1 );

   const auto Q = f_Q;
   for( int i = 0 ; i < n ; ++i )
    for( int j = 0 ; j < n ; ++j )
     f_Q[ std::size_t( i ) * n + j ] =
       Q[ std::size_t( no[ i ] ) * n + no[ j ] ];

   std::vector< double > a( n );
   for( int r = 0 ; r < f_m ; ++r ) {
    double * ar = f_A.data() + std::size_t( r ) * n;
    std::copy( ar , ar + n , a.begin() );
    for( int k = 0 ; k < n ; ++k )
     ar[ k ] = a[ no[ k ] ];
    }
   }
  }

 f_Qs = f_Q;
 f_cs.resize( n );
 for( int k = 0 ; k < n ; ++k ) {
  f_Qs[ std::size_t( k ) * n + k ] += f_E[ k ];
  f_cs[ k ] = f_c[ k ] - 2 * f_E[ k ] * f_ctr[ k ];
  }

 return( true );

 }  // end( FASTQPAMILPSolver::regularize )

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::block_inverse( int l , std::vector< double > & Qi )
 const
{
 const int n = f_n;
 const int k = n - l;
 auto Qs = [ & ]( int i , int j ) {
  return( f_Qs[ std::size_t( l + i ) * n + l + j ] );
  };

 // the Cholesky factor L of the block, which must be positive definite
 double maxd = 0;
 for( int j = 0 ; j < k ; ++j )
  maxd = std::max( maxd , Qs( j , j ) );

 std::vector< double > L( std::size_t( k ) * k , 0 );
 for( int j = 0 ; j < k ; ++j ) {
  double d = Qs( j , j );
  for( int h = 0 ; h < j ; ++h )
   d -= L[ std::size_t( j ) * k + h ] * L[ std::size_t( j ) * k + h ];
  if( ( ! ( d > f_pd_tol * maxd ) ) || ( ! ( d > 0 ) ) )
   return( false );
  const double ljj = std::sqrt( d );
  L[ std::size_t( j ) * k + j ] = ljj;
  for( int i = j + 1 ; i < k ; ++i ) {
   double v = Qs( i , j );
   for( int h = 0 ; h < j ; ++h )
    v -= L[ std::size_t( i ) * k + h ] * L[ std::size_t( j ) * k + h ];
   L[ std::size_t( i ) * k + j ] = v / ljj;
   }
  }

 // the inverse L^{-T} L^{-1}, column by column
 Qi.assign( std::size_t( k ) * k , 0 );
 std::vector< double > w( k );
 for( int c = 0 ; c < k ; ++c ) {
  for( int i = 0 ; i < k ; ++i ) {  // L w = e_c
   double v = ( i == c ) ? 1 : 0;
   for( int h = 0 ; h < i ; ++h )
    v -= L[ std::size_t( i ) * k + h ] * w[ h ];
   w[ i ] = v / L[ std::size_t( i ) * k + i ];
   }
  for( int i = k - 1 ; i >= 0 ; --i ) {  // L' w = w
   double v = w[ i ];
   for( int h = i + 1 ; h < k ; ++h )
    v -= L[ std::size_t( h ) * k + i ] * w[ h ];
   w[ i ] = v / L[ std::size_t( i ) * k + i ];
   }
  for( int i = 0 ; i < k ; ++i )
   Qi[ std::size_t( i ) * k + c ] = w[ i ];
  }

 return( true );
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::dual_hessian( int l ,
				      const std::vector< double > & Qi ,
				      std::vector< double > & Qt ) const
{
 const int n = f_n;
 const int m = f_m;
 const int k = n - l;

 std::vector< double > T( std::size_t( k ) * m , 0 );  // Qi A_l'
 for( int i = 0 ; i < k ; ++i )
  for( int r = 0 ; r < m ; ++r ) {
   const double * a = f_A.data() + std::size_t( r ) * n + l;
   double v = 0;
   for( int j = 0 ; j < k ; ++j )
    v += Qi[ std::size_t( i ) * k + j ] * a[ j ];
   T[ std::size_t( i ) * m + r ] = v;
   }

 Qt.assign( std::size_t( m ) * m , 0 );
 for( int r = 0 ; r < m ; ++r ) {
  const double * a = f_A.data() + std::size_t( r ) * n + l;
  for( int t = r ; t < m ; ++t ) {
   double v = 0;
   for( int i = 0 ; i < k ; ++i )
    v += a[ i ] * T[ std::size_t( i ) * m + t ];
   Qt[ std::size_t( r ) * m + t ] = Qt[ std::size_t( t ) * m + r ] = v / 4;
   }
  }
 }

/*--------------------------------------------------------------------------*/

std::shared_ptr< const FQDepthData > FASTQPAMILPSolver::depth_data( void )
{
 const int n = f_n;
 const int m = f_m;
 const int n1 = f_n1;

 auto D = std::make_shared< FQDepthData >();
 D->n = n;
 D->n1 = n1;
 D->m = m;
 D->nD = f_nD;
 D->prox = f_prox;
 D->eps_factor = f_eps_factor;
 D->pd_tol = f_pd_tol;
 D->perm = f_perm;
 D->Qs = f_Qs;
 D->A = f_A;

 // ( Q + E )^{-1}, which must be positive definite
 std::vector< double > Qi;
 if( ! block_inverse( 0 , Qi ) )
  return( nullptr );
 D->Qi0 = Qi;

 // the Hessian of the dual of the root, A ( Q + E )^{-1} A' / 4
 std::vector< double > Qt;
 dual_hessian( 0 , Qi , Qt );

 // the last column of each row
 std::vector< int > last( m , -1 );
 for( int r = 0 ; r < m ; ++r )
  for( int j = n - 1 ; j >= 0 ; --j )
   if( f_A[ std::size_t( r ) * n + j ] != 0 ) {
    last[ r ] = j;
    break;
    }

 D->z.assign( n1 , {} );
 D->Az.assign( n1 , {} );
 D->s.assign( n1 , 0 );
 D->Qt.assign( n1 + 1 , {} );
 D->lmax.assign( n1 + 1 , 0 );
 D->eps.assign( n1 + 1 , 1 );

 // the depths l = 0 ... n1 - 1, Qi being ( Q + E )_l^{-1}, of size k = n - l
 for( int l = 0 ; l <= n1 ; ++l ) {
  const int k = n - l;
  if( time_up() )
   return( nullptr );

  // past the shifted integer variables, and at the leaves if continuous
  // variables are shifted, the data are computed afresh rather than by
  // Schur complements, which have accumulated the errors of Q + E
  if( ( l > 0 ) && ( ( l == f_nD ) || ( f_prox && ( l == n1 ) ) ) ) {
   if( ! block_inverse( l , Qi ) )
    return( nullptr );
   dual_hessian( l , Qi , Qt );
   }

  // a row on fixed variables alone has an exactly zero row of the Hessian,
  // which the downdates only leave tiny: the dual must see it unbounded
  // when the row is violated
  for( int r = 0 ; r < m ; ++r )
   if( last[ r ] < l )
    for( int t = 0 ; t < m ; ++t )
     Qt[ std::size_t( r ) * m + t ] = Qt[ std::size_t( t ) * m + r ] = 0;

  D->lmax[ l ] = max_eigenvalue( Qt , m );
  D->eps[ l ] = ( D->lmax[ l ] > 0 ) ? f_eps_factor / ( 2 * D->lmax[ l ] )
				     : 1;
  D->Qt[ l ] = Qt;

  if( l == n1 )
   break;

  // u = Q_l^{-1} e_1 and the direction z^l = u / u_1 along which the
  // minimum moves when the first free variable is fixed
  const double u0 = Qi[ 0 ];
  if( ! ( u0 > 0 ) )
   return( nullptr );
  auto & z = D->z[ l ];
  z.resize( k );
  for( int j = 0 ; j < k ; ++j )
   z[ j ] = Qi[ std::size_t( j ) * k ] / u0;
  D->s[ l ] = 1 / u0;

  auto & Az = D->Az[ l ];
  Az.assign( m , 0 );
  for( int r = 0 ; r < m ; ++r ) {
   const double * a = f_A.data() + std::size_t( r ) * n + l;
   double v = 0;
   for( int j = 0 ; j < k ; ++j )
    v += a[ j ] * z[ j ];
   Az[ r ] = v;
   }

  // the next depth: Q_{l+1}^{-1} is the Schur complement of the first
  // pivot of Q_l^{-1}, and the Hessian of the dual loses ( A u )( A u )'
  // / ( 4 u_1 ) = u_1 A z^l ( A z^l )' / 4
  for( int r = 0 ; r < m ; ++r )
   for( int t = 0 ; t < m ; ++t )
    Qt[ std::size_t( r ) * m + t ] -= u0 * Az[ r ] * Az[ t ] / 4;

  std::vector< double > Qn( std::size_t( k - 1 ) * ( k - 1 ) );
  for( int i = 1 ; i < k ; ++i ) {
   const double ui = Qi[ std::size_t( i ) * k ];
   for( int j = 1 ; j < k ; ++j )
    Qn[ std::size_t( i - 1 ) * ( k - 1 ) + j - 1 ] =
      Qi[ std::size_t( i ) * k + j ] - ui * Qi[ j ] / u0;
   }
  Qi.swap( Qn );
  }

 // the data of the leaves: Q_{n1}^{-1} and - Q_{n1}^{-1} A_{n1}' / 2
 const int k = n - n1;
 D->Qil = Qi;
 D->Wl.assign( std::size_t( k ) * m , 0 );
 for( int j = 0 ; j < k ; ++j )
  for( int r = 0 ; r < m ; ++r ) {
   const double * a = f_A.data() + std::size_t( r ) * n + n1;
   double v = 0;
   for( int t = 0 ; t < k ; ++t )
    v += Qi[ std::size_t( j ) * k + t ] * a[ t ];
   D->Wl[ std::size_t( j ) * m + r ] = -v / 2;
   }

 return( D );

 }  // end( FASTQPAMILPSolver::depth_data )

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::depth_data_fits( const FQDepthData & dd ) const
{
 return( dd.same_source( f_n , f_n1 , f_m , f_nD , f_prox , f_eps_factor ,
			 f_pd_tol , f_perm , f_Qs , f_A ) );
 }

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::preprocess( void )
{
 const int n = f_n;
 const int m = f_m;

 if( f_dd && depth_data_fits( *f_dd ) )
  ++f_dd_reused;
 else {
  f_dd = depth_data();
  if( ! f_dd )
   return( false );
  ++f_dd_built;
  }

 // the minimum with no row, - ( Q + E )^{-1} c / 2, and its value c' x / 2
 // plus the constant of the shift
 const auto & Qi = f_dd->Qi0;
 f_xroot.assign( n , 0 );
 f_froot = f_K;
 for( int i = 0 ; i < n ; ++i ) {
  double v = 0;
  for( int j = 0 ; j < n ; ++j )
   v += Qi[ std::size_t( i ) * n + j ] * f_cs[ j ];
  f_xroot[ i ] = -v / 2;
  f_froot += f_cs[ i ] * f_xroot[ i ] / 2;
  }

 // the workspace of FAST-QPA
 for( auto * w : { &w_xt , &w_gt , &w_d , &w_y , &w_r , &w_p , &w_Qp , &w_xb ,
		   &w_gb ,
		   &w_xn , &w_gn , &w_x2 , &w_g2 , &w_pl } )
  w->assign( m , 0 );
 w_N.resize( m );

 return( true );

 }  // end( FASTQPAMILPSolver::preprocess )

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::max_eigenvalue( std::vector< double > M , int k )
{
 // cyclic Jacobi rotations until the off-diagonal part is negligible
 if( k == 0 )
  return( 0 );

 double fro = 0;
 for( auto v : M )
  fro += v * v;
 if( fro == 0 )
  return( 0 );

 for( int sweep = 0 ; sweep < 100 ; ++sweep ) {
  double off = 0;
  for( int p = 0 ; p < k ; ++p )
   for( int q = p + 1 ; q < k ; ++q )
    off += M[ std::size_t( p ) * k + q ] * M[ std::size_t( p ) * k + q ];
  if( off <= 1e-30 * fro )
   break;

  for( int p = 0 ; p < k ; ++p )
   for( int q = p + 1 ; q < k ; ++q ) {
    const double apq = M[ std::size_t( p ) * k + q ];
    if( apq == 0 )
     continue;
    const double app = M[ std::size_t( p ) * k + p ];
    const double aqq = M[ std::size_t( q ) * k + q ];
    const double theta = ( aqq - app ) / ( 2 * apq );
    const double t = ( theta >= 0 ? 1 : -1 ) /
		     ( std::abs( theta ) + std::sqrt( theta * theta + 1 ) );
    const double c = 1 / std::sqrt( t * t + 1 );
    const double s = t * c;
    for( int r = 0 ; r < k ; ++r ) {  // columns p and q
     const double mrp = M[ std::size_t( r ) * k + p ];
     const double mrq = M[ std::size_t( r ) * k + q ];
     M[ std::size_t( r ) * k + p ] = c * mrp - s * mrq;
     M[ std::size_t( r ) * k + q ] = s * mrp + c * mrq;
     }
    for( int r = 0 ; r < k ; ++r ) {  // rows p and q
     const double mpr = M[ std::size_t( p ) * k + r ];
     const double mqr = M[ std::size_t( q ) * k + r ];
     M[ std::size_t( p ) * k + r ] = c * mpr - s * mqr;
     M[ std::size_t( q ) * k + r ] = s * mpr + c * mqr;
     }
    }
  }

 double lmax = 0;
 for( int p = 0 ; p < k ; ++p )
  lmax = std::max( lmax , M[ std::size_t( p ) * k + p ] );

 // a margin for the rounding, an overestimate being harmless
 return( lmax * ( 1 + 1e-10 ) );
 }

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::eval_dual( int l , const double * ct ,
				     const double * x , double * g ) const
{
 // g = 2 Qt x + ct over the nonzeros of x, and q = x' ( g + ct ) / 2
 const int m = f_m;
 const double * Qt = f_dd->Qt[ l ].data();
 std::copy( ct , ct + m , g );
 for( int j = 0 ; j < m ; ++j )
  if( x[ j ] != 0 ) {
   const double xj = 2 * x[ j ];
   const double * col = Qt + std::size_t( j ) * m;  // Qt is symmetric
   for( int i = 0 ; i < m ; ++i )
    g[ i ] += col[ i ] * xj;
   }

 double q = 0;
 for( int i = 0 ; i < m ; ++i )
  if( x[ i ] != 0 )
   q += x[ i ] * ( g[ i ] + ct[ i ] );
 return( q / 2 );
 }

/*--------------------------------------------------------------------------*/

static double steady_seconds( void )
{
 return( std::chrono::duration< double >(
	  std::chrono::steady_clock::now().time_since_epoch() ).count() );
 }

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::time_up( void )
{
 if( ( ! f_timed_out ) && ( f_t_end < Inf< double >() ) &&
     ( steady_seconds() > f_t_end ) )
  f_timed_out = true;
 return( f_timed_out );
 }

/*--------------------------------------------------------------------------*/

int FASTQPAMILPSolver::fast_qpa( int l , const double * ct , double qcut ,
				 double tol , double * lam , char * act ,
				 bool use_act , double * g , double & qv ,
				 double lam_big )
{
 const int m = f_m;
 const double * Qt = f_dd->Qt[ l ].data();
 const double eps = f_dd->eps[ l ];
 const double eta = f_eta * f_dd->lmax[ l ];

 double * xt = w_xt.data();
 double * gt = w_gt.data();
 double * d = w_d.data();
 double * y = w_y.data();
 double * r = w_r.data();
 double * p = w_p.data();
 double * Qp = w_Qp.data();
 double * xb = w_xb.data();
 double * gb = w_gb.data();
 double * pl = w_pl.data();
 int * N = w_N.data();

 // the active-set estimate of definition 2, x_i <= eps g_i
 auto estimate = [ & ]( const double * x , const double * gx ) {
  for( int i = 0 ; i < m ; ++i )
   act[ i ] = ! ( x[ i ] > eps * gx[ i ] );
  };

 qv = eval_dual( l , ct , lam , g );
 if( qv <= qcut )
  return( 1 );

 for( int it = 0 ; ; ++it ) {
  if( pg_norm( lam , g , m ) <= tol ) {
   estimate( lam , g );
   return( 0 );
   }

  if( ( it >= std::min( f_max_qp_iter , f_it_cap ) ) || time_up() ) {
   estimate( lam , g );
   return( 2 );
   }

  ++f_qp_it;

  // step 3: the estimate, inherited from the father at the first iteration
  if( ! ( use_act && ( it == 0 ) ) )
   estimate( lam , g );

  // step 4: the active variables to 0, and the gradient there
  std::copy( lam , lam + m , xt );
  std::copy( g , g + m , gt );
  for( int j = 0 ; j < m ; ++j )
   if( act[ j ] && ( lam[ j ] != 0 ) ) {
    const double xj = 2 * lam[ j ];
    const double * col = Qt + std::size_t( j ) * m;
    for( int i = 0 ; i < m ; ++i )
     gt[ i ] -= col[ i ] * xj;
    xt[ j ] = 0;
    }
  double qt = 0;
  for( int i = 0 ; i < m ; ++i )
   if( xt[ i ] != 0 )
    qt += xt[ i ] * ( gt[ i ] + ct[ i ] );
  qt /= 2;

  if( qt <= qcut ) {
   std::copy( xt , xt + m , lam );
   std::copy( gt , gt + m , g );
   qv = qt;
   return( 1 );
   }

  int nN = 0;
  for( int i = 0 ; i < m ; ++i )
   if( ! act[ i ] )
    N[ nN++ ] = i;

  // step 6: algorithm 2, the conjugate gradient on min y' Qt_NN y + gt_N' y
  // giving the direction d_N (truncated at the first direction of small
  // curvature) and the candidate x_bar = x_tilde + y
  bool check = true;
  bool ray = false;
  int nl = 0;
  double rr = 0;
  for( int h = 0 ; h < nN ; ++h ) {
   r[ h ] = gt[ N[ h ] ];
   p[ h ] = -r[ h ];
   y[ h ] = 0;
   rr += r[ h ] * r[ h ];
   }
  const double rr0 = rr;

  for( ; ; ) {
   if( rr <= 1e-30 * std::max( rr0 , 1.0 ) )
    break;

   double pQp = 0;
   double pp = 0;
   for( int h = 0 ; h < nN ; ++h ) {
    const double * row = Qt + std::size_t( N[ h ] ) * m;
    double v = 0;
    for( int t = 0 ; t < nN ; ++t )
     v += row[ N[ t ] ] * p[ t ];
    Qp[ h ] = v;
    pQp += p[ h ] * v;
    pp += p[ h ] * p[ h ];
    }

   // the first direction of small curvature is kept as a candidate
   // direction of recession
   if( ( ! ray ) && ( pQp <= eta * pp ) ) {
    std::copy( p , p + nN , pl );
    ray = true;
    }

   if( ! ( pQp > 0 ) )
    break;

   if( check && ( pQp <= eta * pp ) ) {
    for( int h = 0 ; h < nN ; ++h )
     d[ h ] = ( nl == 0 ) ? -gt[ N[ h ] ] : y[ h ];
    check = false;
    }

   const double alpha = rr / ( 2 * pQp );
   double rrn = 0;
   for( int h = 0 ; h < nN ; ++h ) {
    y[ h ] += alpha * p[ h ];
    r[ h ] += 2 * alpha * Qp[ h ];
    rrn += r[ h ] * r[ h ];
    }
   ++nl;
   if( nl > 2 * nN + 5 )
    break;

   const double beta = rrn / rr;
   for( int h = 0 ; h < nN ; ++h )
    p[ h ] = -r[ h ] + beta * p[ h ];
   rr = rrn;
   }

  if( check )
   for( int h = 0 ; h < nN ; ++h )
    d[ h ] = ( nl == 0 ) ? -gt[ N[ h ] ] : y[ h ];

  double dd = 0;
  double gd = 0;
  for( int h = 0 ; h < nN ; ++h ) {
   dd += d[ h ] * d[ h ];
   gd += gt[ N[ h ] ] * d[ h ];
   }

  // step 8: the optimality of x_bar
  std::fill( xb , xb + m , 0.0 );
  bool xbfeas = true;
  for( int h = 0 ; h < nN ; ++h ) {
   const double v = xt[ N[ h ] ] + ( ( nl == 0 ) ? -gt[ N[ h ] ] : y[ h ] );
   xb[ N[ h ] ] = v;
   if( v < 0 )
    xbfeas = false;
   }
  if( xbfeas ) {
   const double qb = eval_dual( l , ct , xb , gb );
   if( ( qb <= qcut ) || ( pg_norm( xb , gb , m ) <= tol ) ) {
    std::copy( xb , xb + m , lam );
    std::copy( gb , gb + m , g );
    qv = qb;
    if( qb <= qcut )
     return( 1 );
    estimate( lam , g );
    return( 0 );
    }
   }

  // no descent direction on N: go on from x_tilde with a new estimate
  if( ( dd == 0 ) || ( ! ( gd < 0 ) ) ) {
   std::copy( xt , xt + m , lam );
   std::copy( gt , gt + m , g );
   qv = qt;
   use_act = false;
   continue;
   }

  // step 9: the projected Armijo line search along d
  double * xn = w_xn.data();
  double * gn = w_gn.data();
  double alpha = 1;
  double qn = 0;
  bool accepted = false;
  int j = 0;
  for( ; j < 60 ; ++j , alpha *= f_delta ) {
   std::fill( xn , xn + m , 0.0 );
   for( int h = 0 ; h < nN ; ++h )
    xn[ N[ h ] ] = std::max( 0.0 , xt[ N[ h ] ] + alpha * d[ h ] );
   qn = eval_dual( l , ct , xn , gn );
   // a decrease within the rounding of the value accepts the unit step,
   // which may change the active set, the only progress left near the
   // optimum of a badly conditioned dual
   if( ( qn <= qt + f_gamma * alpha * gd ) ||
       ( ( j == 0 ) &&
	 ( qn <= qt + FQ_ROUND * std::max( 1.0 , std::abs( qt ) ) ) ) ) {
    accepted = true;
    break;
    }
   }

  if( ! accepted ) {
   std::copy( xt , xt + m , lam );
   std::copy( gt , gt + m , g );
   qv = qt;
   estimate( lam , g );
   return( 3 );
   }

  // the unit step accepted while the slope along d is still more than half
  // of that at x_tilde, as it is along a direction of recession of an
  // unbounded dual: the step is doubled as long as the value keeps
  // decreasing enough, so that the value of the dual reaches the cutoff in
  // a few iterations
  auto slope = [ & ]( const double * x , const double * gx ,
		      const double * dir ) {
   double sl = 0;
   for( int h = 0 ; h < nN ; ++h )
    if( ( x[ N[ h ] ] > 0 ) || ( dir[ h ] > 0 ) )
     sl += gx[ N[ h ] ] * dir[ h ];
   return( sl );
   };

  if( ( j == 0 ) && ( slope( xn , gn , d ) < gd / 2 ) ) {
   double * x2 = w_x2.data();
   double * g2 = w_g2.data();
   for( int t = 0 ; ( t < 100 ) && ( qn > qcut ) ; ++t ) {
    const double a2 = 2 * alpha;
    std::fill( x2 , x2 + m , 0.0 );
    for( int h = 0 ; h < nN ; ++h )
     x2[ N[ h ] ] = std::max( 0.0 , xt[ N[ h ] ] + a2 * d[ h ] );
    const double q2 = eval_dual( l , ct , x2 , g2 );
    if( ! ( ( q2 <= qt + f_gamma * a2 * gd ) && ( q2 < qn ) ) )
     break;
    alpha = a2;
    qn = q2;
    std::swap( w_xn , w_x2 );
    std::swap( w_gn , w_g2 );
    xn = w_xn.data();
    gn = w_gn.data();
    x2 = w_x2.data();
    g2 = w_g2.data();
    if( slope( xn , gn , d ) >= gd / 2 )
     break;
    }
   }

  // along the direction of small curvature, if the value keeps decreasing
  // along it from the new point, the step is doubled as long as it does:
  // along a direction of recession of an unbounded dual the value reaches
  // the cutoff, or the multipliers grow enough to be a certificate of
  // infeasibility, in a few iterations, rather than growing linearly
  if( ray && ( qn > qcut ) ) {
   double * x2 = w_x2.data();
   double * g2 = w_g2.data();
   double pn = 0;
   for( int h = 0 ; h < nN ; ++h )
    pn += pl[ h ] * pl[ h ];
   double beta = ( dd > 0 ) && ( pn > 0 ) ? std::sqrt( dd / pn ) : 1;
   for( int t = 0 ; ( t < 100 ) && ( qn > qcut ) ; ++t , beta *= 2 ) {
    const double s0 = slope( xn , gn , pl );
    if( ! ( s0 < 0 ) )
     break;
    std::copy( xn , xn + m , x2 );
    for( int h = 0 ; h < nN ; ++h )
     x2[ N[ h ] ] = std::max( 0.0 , xn[ N[ h ] ] + beta * pl[ h ] );
    const double q2 = eval_dual( l , ct , x2 , g2 );
    if( ! ( q2 <= qn + f_gamma * beta * s0 ) )
     break;
    qn = q2;
    std::swap( w_xn , w_x2 );
    std::swap( w_gn , w_g2 );
    xn = w_xn.data();
    gn = w_gn.data();
    x2 = w_x2.data();
    g2 = w_g2.data();
    }
   }

  std::copy( xn , xn + m , lam );
  std::copy( gn , gn + m , g );
  qv = qn;
  if( qv <= qcut )
   return( 1 );

  if( *std::max_element( lam , lam + m ) > lam_big ) {
   estimate( lam , g );
   return( 4 );
   }
  }
 }  // end( FASTQPAMILPSolver::fast_qpa )

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::infeasible( int l , const double * ct ,
				    const double * xh ,
				    const double * lam ) const
{
 // u = lam / sum( lam ) proves the rows of the node infeasible if u' A_l =
 // 0 and u' b < 0, b being their right-hand sides after the fixings, i.e.,
 // u' ct + u' A_l xh with xh the minimum with no row
 const int n = f_n;
 const int m = f_m;
 const int k = n - l;

 double su = 0;
 for( int r = 0 ; r < m ; ++r )
  su += lam[ r ];
 if( ! ( su > 0 ) )
  return( false );

 double ub = 0;
 double amax = 0;
 std::vector< double > ua( k , 0 );
 for( int r = 0 ; r < m ; ++r ) {
  const double ur = lam[ r ] / su;
  ub += ur * ct[ r ];
  if( ur == 0 )
   continue;
  const double * a = f_A.data() + std::size_t( r ) * n + l;
  for( int j = 0 ; j < k ; ++j ) {
   ua[ j ] += ur * a[ j ];
   amax = std::max( amax , std::abs( a[ j ] ) );
   }
  }

 double res = 0;
 for( int j = 0 ; j < k ; ++j ) {
  res = std::max( res , std::abs( ua[ j ] ) );
  ub += ua[ j ] * xh[ j ];
  }

 return( ( res <= 1e-9 * std::max( amax , 1.0 ) ) && ( ub < -f_feas_tol ) );
 }

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::value_of( const std::vector< double > & x ) const
{
 const int n = f_n;
 double v = 0;
 for( int i = 0 ; i < n ; ++i ) {
  double qx = 0;
  const double * row = f_Q.data() + std::size_t( i ) * n;
  for( int j = 0 ; j < n ; ++j )
   qx += row[ j ] * x[ j ];
  v += x[ i ] * ( qx + f_c[ i ] );
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::prune_eps( double ub ) const
{
 const double abs_acc = is_finite( f_abs_acc ) ? f_abs_acc : 0;
 const double rel_acc = is_finite( f_rel_acc ) ? f_rel_acc : 0;
 return( std::max( abs_acc , rel_acc * std::max( 1.0 , std::abs( ub ) ) ) );
 }

/*--------------------------------------------------------------------------*/

int FASTQPAMILPSolver::prox_leaf( const std::vector< double > & fix ,
				  std::vector< double > & lam ,
				  std::vector< char > & act , bool use_act ,
				  double tol , std::vector< double > & x ,
				  bool from_x )
{
 const int n = f_n;
 const int n1 = f_n1;
 const int m = f_m;
 const int k = n - n1;

 // the linear term of the free variables, c_j + 2 sum_i Q_ji r_i, and the
 // right-hand sides of the rows after the fixings
 std::vector< double > cb( k );
 for( int j = 0 ; j < k ; ++j ) {
  const double * row = f_Q.data() + std::size_t( n1 + j ) * n;
  double v = f_c[ n1 + j ];
  for( int i = 0 ; i < n1 ; ++i )
   v += 2 * row[ i ] * fix[ i ];
  cb[ j ] = v;
  }

 std::vector< double > bf( m );
 for( int r = 0 ; r < m ; ++r ) {
  const double * a = f_A.data() + std::size_t( r ) * n;
  double v = f_b[ r ];
  for( int i = 0 ; i < n1 ; ++i )
   v -= a[ i ] * fix[ i ];
  bf[ r ] = v;
  }

 // the centre of the proximal term
 std::vector< double > xc( k );
 for( int j = 0 ; j < k ; ++j )
  xc[ j ] = from_x ? x[ n1 + j ] : f_ctr[ n1 + j ];
 x.resize( n );
 for( int i = 0 ; i < n1 ; ++i )
  x[ i ] = fix[ i ];

 lam.resize( m , 0 );
 act.resize( m , 0 );
 std::vector< double > cs( k ) , xh( k ) , xn( k ) , dx( k ) , dxp( k , 0 );
 std::vector< double > ct( m ) , g( m );
 const int maxit = f_prox ? f_max_prox_iter : 1;
 // with the multipliers fixed, the iterates would move by the same step
 // along the kernel forever: the dual is solved to a tolerance below that
 // of the stationarity, which its projected gradient bounds; since an error
 // in the slack of a row moves x_C by about that error divided by E, the
 // residual 2 E ( xc - xn ) that stops the iterations is that error, at
 // most, only if the dual is solved to dblFQProxTol times the gradient of
 // f (and 1) over 4 E, which matters with a large E
 double ptol = f_prox ? std::min( tol , f_prox_tol / 2 ) : tol;
 if( f_prox ) {
  double emax = 0;
  double cmax = 0;
  for( int j = 0 ; j < k ; ++j ) {
   emax = std::max( emax , f_E[ n1 + j ] );
   cmax = std::max( cmax , std::abs( cb[ j ] ) );
   }
  if( emax > 0 )
   ptol = std::min( ptol , f_prox_tol * std::max( 1.0 , cmax ) /
                           ( 4 * emax ) );
  }
 int settled = 0;
 bool feasible = false;

 for( int it = 0 ; it < maxit ; ++it ) {
  if( time_up() )
   return( 3 );
  // the minimum with no row of f + sum_j E_jj ( x_j - xc_j )^2, whose
  // linear term is cb - 2 E xc, and the right-hand sides of its dual
  for( int j = 0 ; j < k ; ++j )
   cs[ j ] = cb[ j ] - 2 * f_E[ n1 + j ] * xc[ j ];
  for( int j = 0 ; j < k ; ++j ) {
   const double * row = f_dd->Qil.data() + std::size_t( j ) * k;
   double v = 0;
   for( int t = 0 ; t < k ; ++t )
    v += row[ t ] * cs[ t ];
   xh[ j ] = -v / 2;
   }
  for( int r = 0 ; r < m ; ++r ) {
   const double * a = f_A.data() + std::size_t( r ) * n + n1;
   double v = 0;
   for( int j = 0 ; j < k ; ++j )
    v += a[ j ] * xh[ j ];
   ct[ r ] = bf[ r ] - v;
   }

  if( f_prox )
   ++f_prox_it;
  double qv;
  int res = fast_qpa( n1 , ct.data() , -Inf< double >() , ptol ,
		      lam.data() , act.data() , use_act , g.data() , qv ,
		      Inf< double >() );
  // the multipliers of the previous iteration may be a start from which
  // FAST-QPA stalls: once more from 0
  if( ( res >= 2 ) && use_act && ( ! f_timed_out ) ) {
   std::fill( lam.begin() , lam.end() , 0 );
   res = fast_qpa( n1 , ct.data() , -Inf< double >() , ptol , lam.data() ,
		   act.data() , false , g.data() , qv , Inf< double >() );
   }
  use_act = true;
  if( f_timed_out || ( res == 1 ) ||
      ( res == 3 && pg_norm( lam.data() , g.data() , m ) > f_feas_tol ) )
   return( 3 );

  // the gradient of the dual is the slack of the rows
  feasible = true;
  for( int r = 0 ; r < m ; ++r )
   if( g[ r ] < -f_feas_tol * f_bsc[ r ] ) {
    feasible = false;
    break;
    }

  for( int j = 0 ; j < k ; ++j ) {
   const double * w = f_dd->Wl.data() + std::size_t( j ) * m;
   double v = xh[ j ];
   for( int r = 0 ; r < m ; ++r )
    v += w[ r ] * lam[ r ];
   xn[ j ] = v;
   }
  std::copy( xn.begin() , xn.end() , x.begin() + n1 );

  if( ! f_prox )
   return( feasible ? 0 : 3 );

  // the stationarity of f is violated by 2 E ( xc - xn ) alone, to be
  // compared with its gradient 2 Q xn + cb
  double res_d = 0;
  double dmax = 0;
  double gmax = 0;
  for( int j = 0 ; j < k ; ++j ) {
   dx[ j ] = xn[ j ] - xc[ j ];
   res_d = std::max( res_d , 2 * f_E[ n1 + j ] * std::abs( dx[ j ] ) );
   dmax = std::max( dmax , std::abs( dx[ j ] ) );
   const double * row = f_Q.data() + std::size_t( n1 + j ) * n + n1;
   double v = cb[ j ];
   for( int t = 0 ; t < k ; ++t )
    v += 2 * row[ t ] * xn[ t ];
   gmax = std::max( gmax , std::abs( v ) );
   }
  if( feasible && ( res_d <= f_prox_tol * std::max( 1.0 , gmax ) ) )
   return( 0 );

  // a displacement that no longer changes may be a direction of recession
  if( dmax > 0 ) {
   double dd = 0;
   for( int j = 0 ; j < k ; ++j )
    dd = std::max( dd , std::abs( dx[ j ] - dxp[ j ] ) );
   settled = ( dd <= FQ_REC_SETTLE * dmax ) ? settled + 1 : 0;
   if( settled >= FQ_REC_STEPS ) {
    if( recession( cb , dx ) )
     return( 1 );
    // a displacement along which f is linear and decreasing, but that some
    // row stops, would be repeated by a step of about the gradient over 2
    // E until that row is active: the centre goes there at once
    const double alpha = drift_step( cb , dx , g.data() );
    if( feasible && ( alpha > 1 ) ) {
     for( int j = 0 ; j < k ; ++j )
      xn[ j ] += alpha * dx[ j ];
     std::copy( xn.begin() , xn.end() , x.begin() + n1 );
     settled = 0;
     }
    }
   }

  dxp.swap( dx );
  xc.swap( xn );
  }

 return( feasible ? 2 : 3 );

 }  // end( FASTQPAMILPSolver::prox_leaf )

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::drift_step( const std::vector< double > & cb ,
				      const std::vector< double > & u ,
				      const double * slack ) const
{
 // u / || u ||_inf must have Q u = 0 and cb' u < 0 on the continuous
 // variables, within the tolerances of recession(); the step is then the
 // largest that keeps the rows feasible, at least one of them increasing
 const int n = f_n;
 const int n1 = f_n1;
 const int k = n - n1;

 double um = 0;
 for( int j = 0 ; j < k ; ++j )
  um = std::max( um , std::abs( u[ j ] ) );
 if( ! ( um > 0 ) )
  return( 0 );

 for( int j = 0 ; j < k ; ++j ) {
  const double * row = f_Q.data() + std::size_t( n1 + j ) * n + n1;
  double v = 0;
  for( int t = 0 ; t < k ; ++t )
   v += row[ t ] * u[ t ];
  if( std::abs( v ) > FQ_REC_TOL * f_qs * um )
   return( 0 );
  }

 double cu = 0;
 double cm = 0;
 for( int j = 0 ; j < k ; ++j ) {
  cu += cb[ j ] * u[ j ];
  cm = std::max( cm , std::abs( cb[ j ] ) );
  }
 if( ! ( cu < -FQ_REC_TOL * std::max( 1.0 , cm ) * um ) )
  return( 0 );

 double alpha = Inf< double >();
 for( int r = 0 ; r < f_m ; ++r ) {
  const double * a = f_A.data() + std::size_t( r ) * n + n1;
  double v = 0;
  double am = 0;
  for( int j = 0 ; j < k ; ++j ) {
   v += a[ j ] * u[ j ];
   am = std::max( am , std::abs( a[ j ] ) );
   }
  if( v > FQ_REC_TOL * std::max( 1.0 , am ) * um )
   alpha = std::min( alpha , std::max( slack[ r ] , 0.0 ) / v );
  }
 return( is_finite( alpha ) ? alpha : 0 );
 }

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::recession( const std::vector< double > & cb ,
				   const std::vector< double > & u ) const
{
 // u / || u ||_inf must have Q u = 0 , A u <= 0 and cb' u < 0 on the
 // continuous variables, within tolerances relative to the data
 const int n = f_n;
 const int n1 = f_n1;
 const int k = n - n1;

 double um = 0;
 for( int j = 0 ; j < k ; ++j )
  um = std::max( um , std::abs( u[ j ] ) );
 if( ! ( um > 0 ) )
  return( false );

 for( int j = 0 ; j < k ; ++j ) {
  const double * row = f_Q.data() + std::size_t( n1 + j ) * n + n1;
  double v = 0;
  for( int t = 0 ; t < k ; ++t )
   v += row[ t ] * u[ t ];
  if( std::abs( v ) > FQ_REC_TOL * f_qs * um )
   return( false );
  }

 for( int r = 0 ; r < f_m ; ++r ) {
  const double * a = f_A.data() + std::size_t( r ) * n + n1;
  double v = 0;
  double am = 0;
  for( int j = 0 ; j < k ; ++j ) {
   v += a[ j ] * u[ j ];
   am = std::max( am , std::abs( a[ j ] ) );
   }
  if( v > FQ_REC_TOL * std::max( 1.0 , am ) * um )
   return( false );
  }

 double cu = 0;
 double cm = 0;
 for( int j = 0 ; j < k ; ++j ) {
  cu += cb[ j ] * u[ j ];
  cm = std::max( cm , std::abs( cb[ j ] ) );
  }
 return( cu < -FQ_REC_TOL * std::max( 1.0 , cm ) * um );
 }

/*--------------------------------------------------------------------------*/

int FASTQPAMILPSolver::prepare_search(
				  std::chrono::steady_clock::time_point t0 )
{
 auto elapsed = [ & ]() {
  return(
    std::chrono::duration< double >( std::chrono::steady_clock::now() - t0 )
      .count() );
  };

 f_has_sol = false;
 f_timed_out = false;
 // what is left of dblMaxTime, the limit of the whole compute() [see
 // MILPSolver::time_left()]
 f_t_end = steady_seconds() + time_left( f_max_time );
 f_UB = Inf< double >();
 f_LB = -Inf< double >();
 f_nodes = f_qp_it = f_root_it = f_prox_it = 0;
 f_x.clear();

 if( f_dirty ) {
  convert();
  f_reg = regularize();
  f_dirty = false;
  f_prep = false;
  }

 if( ! f_reg )
  return( kError );

 if( ! f_prep ) {
  f_pd = preprocess();
  // stopped by dblMaxTime: the next compute() starts it again
  if( f_timed_out ) {
   if( f_log && ( log_verbosity > 0 ) )
    *f_log << "FASTQPAMILPSolver: status " << kStopTime
	   << " before the search, time " << elapsed() << std::endl;
   return( kStopTime );
   }
  f_prep = true;
  }

 if( ! f_pd ) {
  if( f_log && ( log_verbosity > 0 ) )
   *f_log << "FASTQPAMILPSolver: the quadratic part of the Objective is "
	  << "not positive definite" << std::endl;
  return( kError );
  }

 if( f_bad_data ) {
  f_LB = Inf< double >();
  return( kInfeasible );
  }

 return( kOK );

 }  // end( FASTQPAMILPSolver::prepare_search )

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::internal_cutoffs( double & upcut , double & lwcut )
 const
{
 if( f_sign > 0 ) {
  upcut = f_up_cutoff - constant_value;
  lwcut = f_lw_cutoff - constant_value;
  }
 else {
  upcut = constant_value - f_lw_cutoff;
  lwcut = constant_value - f_up_cutoff;
  }
 if( std::isnan( upcut ) )
  upcut = Inf< double >();
 if( std::isnan( lwcut ) )
  lwcut = -Inf< double >();
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::init_path( FQPath & P ) const
{
 const int n = f_n;
 const int n1 = f_n1;
 const int m = f_m;

 P.xh.assign( n1 + 1 , {} );
 P.Axh.assign( n1 + 1 , std::vector< double >( m ) );
 P.lam.assign( n1 + 1 , std::vector< double >( m ) );
 P.act.assign( n1 + 1 , std::vector< char >( m ) );
 for( int l = 0 ; l <= n1 ; ++l )
  P.xh[ l ].resize( n - l );
 P.fu.assign( n1 + 1 , 0 );
 P.corr.assign( n1 + 1 , 0 );
 P.LB.assign( n1 + 1 , 0 );
 P.v.assign( n1 + 1 , 0 );
 P.dn.assign( n1 + 1 , 0 );
 P.up.assign( n1 + 1 , 0 );
 P.dn_open.assign( n1 + 1 , 0 );
 P.up_open.assign( n1 + 1 , 0 );
 P.side.assign( n1 + 1 , 0 );
 P.fix.assign( n1 , 0 );

 P.ct.assign( m , 0 );
 P.g.assign( m , 0 );
 P.xleaf.assign( n , 0 );
 P.xbest.clear();
 P.best_fix.clear();
 P.best_lam.clear();

 P.accepted = P.postponed = P.unbounded = false;
 P.lbu = 0;
 P.unsolved = P.prox_stops = 0;
 P.LBmin = Inf< double >();
 P.lvl = -1;
 P.later.clear();
 P.next_later = 0;
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::set_root( FQPath & P ) const
{
 const int n = f_n;
 const int m = f_m;

 std::copy( f_xroot.begin() , f_xroot.end() , P.xh[ 0 ].begin() );
 for( int r = 0 ; r < m ; ++r ) {
  const double * a = f_A.data() + std::size_t( r ) * n;
  double s = 0;
  for( int j = 0 ; j < n ; ++j )
   s += a[ j ] * f_xroot[ j ];
  P.Axh[ 0 ][ r ] = s;
  }
 P.fu[ 0 ] = f_froot;
 P.corr[ 0 ] = 0;
 }

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::cut( const FQPath & P ) const
{
 return( is_finite( P.UB ) ? std::min( P.UB - prune_eps( P.UB ) , FQ_BIG )
			   : FQ_BIG );
 }

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::eval_node( FQPath & P , int cl , bool use_act ,
				     bool capped )
{
 const int n = f_n;
 const int n1 = f_n1;
 const int m = f_m;
 const FQDepthData & D = *f_dd;
 auto & ct = P.ct;
 auto & g = P.g;
 auto & xleaf = P.xleaf;
 const auto & fix = P.fix;

 ++f_nodes;
 P.accepted = P.postponed = false;
 P.lbu = Inf< double >();
 for( int r = 0 ; r < m ; ++r )
  ct[ r ] = f_b[ r ] - P.Axh[ cl ][ r ];
 const double cp = ( cl > 0 ) ? P.corr[ cl - 1 ] : 0;

 if( ( cl == n1 ) && ( n1 == n ) ) {  // a leaf with no free variable
  for( int r = 0 ; r < m ; ++r )
   if( ct[ r ] < -f_feas_tol * f_bsc[ r ] )
    return( Inf< double >() );
  P.lbu = P.fu[ cl ] - cp;
  if( P.fu[ cl ] < P.UB ) {
   xleaf.assign( fix.begin() , fix.end() );
   const double val = value_of( xleaf );
   if( val < P.UB ) {
    P.UB = val;
    P.xbest = xleaf;
    f_has_sol = P.accepted = true;
    }
   }
  return( P.fu[ cl ] - P.corr[ cl ] );
  }

 const bool leaf = ( cl == n1 );
 const double cutv = cut( P );
 // the bound of the node is fu - qv - corr, which reaches the cutoff when
 // qv <= qcut; with no valid bound only an unbounded dual is cut
 const double qcut = P.fu[ cl ] - ( ( f_early_prune && f_bound_ok )
				    ? cutv + P.corr[ cl ] : FQ_BIG );
 const double tol = leaf ? std::min( f_opt_tol , f_feas_tol ) : f_opt_tol;
 // with no incumbent, a dual that does not converge quickly may be an
 // unbounded one, which no cutoff stops: its node is postponed
 capped = capped && ( ! is_finite( P.UB ) );
 f_it_cap = capped ? 3 * m + 20 : Inf< int >();
 double qv;
 int res;
 for( double lam_big = FQ_LAM_BIG ; ; lam_big *= 1e3 ) {
  res = fast_qpa( cl , ct.data() , qcut , tol , P.lam[ cl ].data() ,
		  P.act[ cl ].data() , use_act , g.data() , qv ,
		  lam_big < FQ_BIG ? lam_big : Inf< double >() );
  if( res != 4 )
   break;
  if( infeasible( cl , ct.data() , P.xh[ cl ].data() ,
		  P.lam[ cl ].data() ) ) {
   f_it_cap = Inf< int >();
   return( Inf< double >() );
   }
  if( capped )
   break;
  use_act = true;
  }
 f_it_cap = Inf< int >();
 // stopped by dblMaxTime: the dual value is a bound all the same
 if( f_timed_out ) {
  P.lbu = f_bound_ok ? P.fu[ cl ] - qv - cp : -Inf< double >();
  return( f_bound_ok ? P.fu[ cl ] - qv - P.corr[ cl ] : -Inf< double >() );
  }
 if( ( m > 0 ) &&
     ( *std::max_element( P.lam[ cl ].begin() , P.lam[ cl ].end() ) >
       FQ_LAM_BIG ) &&
     infeasible( cl , ct.data() , P.xh[ cl ].data() , P.lam[ cl ].data() ) )
  return( Inf< double >() );
 const double lbE = P.fu[ cl ] - qv;  // the bound of the shifted objective
 if( lbE >= FQ_BIG )
  return( Inf< double >() );
 const double lb = f_bound_ok ? lbE - P.corr[ cl ] : -Inf< double >();
 P.lbu = f_bound_ok ? lbE - cp : -Inf< double >();
 if( capped && ( ( res == 2 ) || ( res == 4 ) ) && ( lb < cutv ) ) {
  P.postponed = true;
  return( lb );
  }
 if( ( res == 1 ) || ( lb >= cutv ) || ( ! leaf ) )
  return( lb );

 // a leaf with shifted continuous variables: the proximal-point
 // iterations from the solution of its relaxation, which is the first
 if( f_prox ) {
  for( int i = 0 ; i < n1 ; ++i )
   xleaf[ i ] = fix[ i ];
  for( int j = 0 ; j < n - n1 ; ++j ) {
   const double * w = D.Wl.data() + std::size_t( j ) * m;
   double x = P.xh[ cl ][ j ];
   for( int r = 0 ; r < m ; ++r )
    x += w[ r ] * P.lam[ cl ][ r ];
   xleaf[ n1 + j ] = x;
   }
  const int pr = prox_leaf( fix , P.lam[ cl ] , P.act[ cl ] , true , tol ,
			    xleaf , true );
  if( ( pr == 1 ) && ( n1 == 0 ) ) {
   P.unbounded = true;
   return( -Inf< double >() );
   }
  if( ( pr == 1 ) || ( pr == 3 ) ) {
   ++P.unsolved;
   return( lb );
   }
  if( pr == 2 )
   ++P.prox_stops;
  const double val = value_of( xleaf );
  if( val < P.UB ) {
   P.UB = val;
   P.xbest = xleaf;
   P.best_fix.assign( fix.begin() , fix.end() );
   P.best_lam = P.lam[ cl ];
   f_has_sol = P.accepted = true;
   }
  return( pr == 0 ? val : lb );
  }

 // a leaf: the gradient of the dual is the slack of the rows; a leaf whose
 // dual is not solved and whose primal solution is not feasible is left
 // with its lower bound alone
 for( int r = 0 ; r < m ; ++r )
  if( g[ r ] < -f_feas_tol * f_bsc[ r ] ) {
   ++P.unsolved;
   return( lb );
   }

 // its value is fu + lam' Qt lam, i.e., fu + lam' ( g - ct ) / 2
 double val = P.fu[ cl ];
 for( int r = 0 ; r < m ; ++r )
  val += P.lam[ cl ][ r ] * ( g[ r ] - ct[ r ] ) / 2;
 if( ! ( val < P.UB ) )
  return( lb );

 const int k = n - n1;
 for( int i = 0 ; i < n1 ; ++i )
  xleaf[ i ] = fix[ i ];
 for( int j = 0 ; j < k ; ++j ) {
  const double * w = D.Wl.data() + std::size_t( j ) * m;
  double x = P.xh[ cl ][ j ];
  for( int r = 0 ; r < m ; ++r )
   x += w[ r ] * P.lam[ cl ][ r ];
  xleaf[ n1 + j ] = x;
  }
 val = value_of( xleaf );

 // a bound above the value of the solution is the sign of a dual that is
 // unbounded but for the rounding: the leaf is left with its bound alone
 if( lb > val + prune_eps( val ) ) {
  ++P.unsolved;
  return( lb );
  }

 if( val < P.UB ) {
  P.UB = val;
  P.xbest = xleaf;
  P.best_fix.assign( fix.begin() , fix.end() );
  P.best_lam = P.lam[ cl ];
  f_has_sol = P.accepted = true;
  }
 return( lb );

 }  // end( FASTQPAMILPSolver::eval_node )

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::setup_children( FQPath & P , int l ) const
{
 const FQDepthData & D = *f_dd;
 double vv = P.xh[ l ][ 0 ];
 for( int r = 0 ; r < f_m ; ++r )
  vv -= D.Az[ l ][ r ] * P.lam[ l ][ r ] / ( 2 * D.s[ l ] );
 P.v[ l ] = vv;
 const double fl = std::floor( vv );
 P.dn[ l ] = std::min( fl , f_ihi[ l ] );
 P.dn_open[ l ] = ( P.dn[ l ] >= f_ilo[ l ] );
 P.up[ l ] = std::max( fl + 1 , f_ilo[ l ] );
 P.up_open[ l ] = ( P.up[ l ] <= f_ihi[ l ] );
 }

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::next_child( FQPath & P , int l , double & r ) const
{
 bool down;
 if( P.dn_open[ l ] && P.up_open[ l ] )
  down = ( P.v[ l ] - P.dn[ l ] <= P.up[ l ] - P.v[ l ] );
 else if( P.dn_open[ l ] )
  down = true;
 else if( P.up_open[ l ] )
  down = false;
 else
  return( false );

 if( down ) {
  r = P.dn[ l ];
  P.dn[ l ] -= 1;
  P.dn_open[ l ] = ( P.dn[ l ] >= f_ilo[ l ] );
  P.side[ l ] = 0;
  }
 else {
  r = P.up[ l ];
  P.up[ l ] += 1;
  P.up_open[ l ] = ( P.up[ l ] <= f_ihi[ l ] );
  P.side[ l ] = 1;
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::move_to_child( FQPath & P , int l , double r ) const
{
 const FQDepthData & D = *f_dd;
 const int k = f_n - l;
 const double alpha = r - P.xh[ l ][ 0 ];
 const auto & z = D.z[ l ];
 auto & xc = P.xh[ l + 1 ];
 const auto & xp = P.xh[ l ];
 for( int j = 1 ; j < k ; ++j )
  xc[ j - 1 ] = xp[ j ] + alpha * z[ j ];
 for( int i = 0 ; i < f_m ; ++i )
  P.Axh[ l + 1 ][ i ] = P.Axh[ l ][ i ] + alpha * D.Az[ l ][ i ];
 P.fu[ l + 1 ] = P.fu[ l ] + alpha * alpha * D.s[ l ];
 P.corr[ l + 1 ] = P.corr[ l ];
 if( l < f_nD )  // E_ll ( r - l_l ) ( r - u_l ), the term of x_l = r
  P.corr[ l + 1 ] += f_E[ l ] * ( r - f_ilo[ l ] ) * ( r - f_ihi[ l ] );
 P.fix[ l ] = r;
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::make_child( FQPath & P , int l , double r ) const
{
 move_to_child( P , l , r );
 if( f_warm_start ) {
  P.lam[ l + 1 ] = P.lam[ l ];
  P.act[ l + 1 ] = P.act[ l ];
  }
 else {
  std::fill( P.lam[ l + 1 ].begin() , P.lam[ l + 1 ].end() , 0.0 );
  std::fill( P.act[ l + 1 ].begin() , P.act[ l + 1 ].end() , 0 );
  }
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::close_side( FQPath & P , int l ) const
{
 if( P.side[ l ] == 0 )
  P.dn_open[ l ] = false;
 else
  P.up_open[ l ] = false;
 }

/*--------------------------------------------------------------------------*/

int FASTQPAMILPSolver::search( FQPath & P , int base , bool first_full ,
			       double lwcut )
{
 const int n1 = f_n1;
 int & lvl = P.lvl;

 for( long loop = 0 ; lvl >= base ; ++loop ) {
  if( f_has_sol && ( P.UB <= lwcut ) )
   return( int( kCutOff ) );
  if( f_nodes >= f_max_nodes )
   return( int( kStopIter ) );
  if( time_up() )
   return( int( kStopTime ) );

  // a new incumbent may prune a node of the path
  if( P.LB[ lvl ] >= cut( P ) ) {
   P.LBmin = std::min( P.LBmin , P.LB[ lvl ] );
   --lvl;
   continue;
   }

  double r;
  if( ! next_child( P , lvl , r ) ) {
   --lvl;
   continue;
   }

  make_child( P , lvl , r );
  const int cl = lvl + 1;
  const double lbc = eval_node( P , cl , f_warm_start , ! first_full );
  first_full = false;

  // the side is postponed as a whole, its outer siblings being no less
  // likely to be infeasible
  if( P.postponed ) {
   P.later.push_back(
     { lvl , std::vector< double >( P.fix.begin() , P.fix.begin() + lvl ) ,
       P.lam[ lvl ] , P.act[ lvl ] , P.LB[ lvl ] , P.v[ lvl ] ,
       P.side[ lvl ] == 0 , r } );
   close_side( P , lvl );
   continue;
   }

  // by convexity, the outer siblings of a child whose bound reaches the
  // incumbent, or of a leaf that is the incumbent, are no better; with a
  // shift, the bound is lbu, and a leaf may not be the minimum of f
  const bool exact = ( lvl >= f_nD ) && ( ! f_prox );
  if( cl == n1 ) {
   P.LBmin = std::min( P.LBmin , lbc );
   if( ( P.accepted && exact ) || ( P.lbu >= cut( P ) ) )
    close_side( P , lvl );
   continue;
   }

  if( lbc >= cut( P ) ) {
   P.LBmin = std::min( P.LBmin , lbc );
   if( P.lbu >= cut( P ) )
    close_side( P , lvl );
   continue;
   }

  P.LB[ cl ] = lbc;
  setup_children( P , cl );
  lvl = cl;
  }
 return( int( kOK ) );

 }  // end( FASTQPAMILPSolver::search )

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::post_solve( FQPath & P )
{
 const int n = f_n;
 const int m = f_m;

 f_lam = P.best_lam;
 if( f_has_sol && f_post_solve && ( f_n1 < n ) ) {
  std::vector< double > x( P.xbest );
  auto lm = P.best_lam;
  std::vector< char > ac( m , 0 );
  if( prox_leaf( P.best_fix , lm , ac , false , f_post_opt_tol , x ,
		 true ) == 0 ) {
   const double val = value_of( x );
   if( val <= P.UB + prune_eps( P.UB ) ) {
    P.UB = val;
    P.xbest.swap( x );
    f_lam.swap( lm );
    }
   }
  }
 f_lam.resize( m , 0 );  // none at all if no variable is free
 }

/*--------------------------------------------------------------------------*/

int FASTQPAMILPSolver::guts_of_compute( void )
{
 // the algorithm is all here, not in a library
 PhaseTimer timer( *this , ePhaseSolve );

 const auto t0 = std::chrono::steady_clock::now();
 auto elapsed = [ & ]() {
  return(
    std::chrono::duration< double >( std::chrono::steady_clock::now() - t0 )
      .count() );
  };

 if( const int st = prepare_search( t0 ) ; st != kOK )
  return( f_status = st );

 const int n = f_n;
 const int n1 = f_n1;
 const int m = f_m;

 // the cutoffs, in the internal form (minimization, no constant term)
 double upcut , lwcut;
 internal_cutoffs( upcut , lwcut );

 // the state of the nodes along the current path, one per depth
 FQPath P;
 init_path( P );
 P.UB = upcut;
 set_root( P );

 int stop = kOK;

 // the root
 const double lbroot = eval_node( P , 0 , false , false );
 f_root_it = f_qp_it;
 if( P.unbounded ) {
  f_LB = f_UB = -Inf< double >();
  if( f_log && ( log_verbosity > 0 ) )
   *f_log << "FASTQPAMILPSolver: status " << kUnbounded << ", "
	  << f_prox_it << " proximal-point iterations, rows " << m
	  << ", time " << elapsed() << std::endl;
  return( f_status = kUnbounded );
  }
 if( n1 == 0 )
  P.LBmin = lbroot;
 else if( lbroot >= cut( P ) )
  P.LBmin = lbroot;
 else {
  P.LB[ 0 ] = lbroot;
  setup_children( P , 0 );
  P.lvl = 0;
  stop = search( P , 0 , false , lwcut );
  }

 // the postponed sides, each from the node it belongs to, rebuilt along
 // its fixings: with an incumbent their nodes are mostly pruned at once
 while( ( stop == kOK ) && ( P.next_later < P.later.size() ) ) {
  const FQPath::Postponed pp = P.later[ P.next_later++ ];
  for( int l = 0 ; l < pp.l ; ++l )
   move_to_child( P , l , pp.fix[ l ] );
  P.lam[ pp.l ] = pp.lam;
  P.act[ pp.l ] = pp.act;
  P.LB[ pp.l ] = pp.lb;
  P.v[ pp.l ] = pp.v;
  P.dn_open[ pp.l ] = P.up_open[ pp.l ] = false;
  if( pp.down ) {
   P.dn[ pp.l ] = pp.r;
   P.dn_open[ pp.l ] = true;
   }
  else {
   P.up[ pp.l ] = pp.r;
   P.up_open[ pp.l ] = true;
   }
  P.lvl = pp.l;
  stop = search( P , pp.l , true , lwcut );
  }

 // a node stopped by dblMaxTime may have been the last one
 if( f_timed_out && ( stop == kOK ) )
  stop = kStopTime;

 // what is still open: the path, and the postponed sides
 if( stop != kOK ) {
  for( int l = 0 ; l <= P.lvl ; ++l )
   P.LBmin = std::min( P.LBmin , P.LB[ l ] );
  for( std::size_t h = P.next_later ; h < P.later.size() ; ++h )
   P.LBmin = std::min( P.LBmin , P.later[ h ].lb );
  }
 else
  P.lvl = -1;

 // the leaf of the incumbent, solved again from scratch (the
 // proximal-point iterations from its solution)
 post_solve( P );

 if( f_has_sol ) {
  f_UB = P.UB;
  f_LB = std::min( P.LBmin , P.UB );
  f_x.assign( n , 0 );
  for( int k = 0 ; k < n ; ++k )
   f_x[ f_perm[ k ] ] = P.xbest[ k ];
  }
 else
  f_LB = ( ( stop == kOK ) && ( P.lvl < 0 ) && ( ! is_finite( upcut ) ) &&
	   ( P.unsolved == 0 ) )
	   ? Inf< double >()
	   : P.LBmin;

 // with the whole tree explored, the bound may still leave a gap if some
 // leaf has not been solved, or has been stopped by intFQMaxProxIter
 if( ( P.lvl < 0 ) && ( stop == kOK ) ) {
  if( f_has_sol )
   stop = ( f_LB >= P.UB - prune_eps( P.UB ) ) ? int( kOK )
	  : ( P.prox_stops > 0 ) ? int( kStopIter ) : int( kLowPrecision );
  else if( P.unsolved > 0 )
   stop = kError;
  else
   stop = is_finite( upcut ) ? int( kCutOff ) : int( kInfeasible );
  }

 if( f_log && ( log_verbosity > 0 ) )
  *f_log << "FASTQPAMILPSolver: status " << stop << ", nodes " << f_nodes
	 << ", FAST-QPA iterations " << f_qp_it << " (root " << f_root_it
	 << "), proximal-point iterations " << f_prox_it << ", rows " << m
	 << ", integer variables " << n1 << " of " << n << " ("
	 << f_nD << " shifted), time " << elapsed() << std::endl;

 return( f_status = stop );

 }  // end( FASTQPAMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

Solver::OFValue FASTQPAMILPSolver::get_lb( void )
{
 if( f_status == kUnEval )
  return( -Inf< OFValue >() );

 // the internal value v is constant_value + v for a minimization and
 // constant_value - v for a maximization
 if( f_sign > 0 )
  return( constant_value + f_LB );
 return( constant_value - f_UB );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FASTQPAMILPSolver::get_ub( void )
{
 if( f_status == kUnEval )
  return( Inf< OFValue >() );

 if( f_sign > 0 )
  return( constant_value + f_UB );
 return( constant_value - f_LB );
 }

/*--------------------------------------------------------------------------*/

bool FASTQPAMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( f_has_sol );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FASTQPAMILPSolver::get_var_value( void )
{
 if( ! f_has_sol )
  return( f_sign > 0 ? Inf< OFValue >() : -Inf< OFValue >() );

 return( constant_value + f_sign * f_UB );
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! f_has_sol )
  throw( std::logic_error( "FASTQPAMILPSolver::get_var_solution: "
			   "no solution available" ) );

 MILPSolver::write_var_solution( f_x , solc );
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! f_has_sol )
  throw( std::logic_error( "FASTQPAMILPSolver::get_dual_solution: "
			   "no solution available" ) );

 /* At the leaf the free variables satisfy 2 Q x + c + A' lam = 0 in the
  * internal form, whose rows are s a' x <= s rhs of the rows of the Block
  * and of the bounds: in the sign of the Block (as the multipliers given by
  * the other :MILPSolver), the row i takes - s lam of each of its internal
  * rows, and the reduced cost of a column is its component of the gradient
  * of the Lagrangian without the bounds, i.e., the multiplier of its bound
  * (that of the value it is fixed to, for an integer variable). */

 const int n = f_n;
 std::vector< double > pi( numrows , 0 );
 std::vector< double > gl( n );
 for( int k = 0 ; k < n ; ++k ) {
  const double * row = f_Q.data() + std::size_t( k ) * n;
  double v = f_c[ k ];
  for( int j = 0 ; j < n ; ++j )
   v += 2 * row[ j ] * f_x[ f_perm[ j ] ];
  gl[ k ] = v;
  }

 for( int r = 0 ; r < f_m ; ++r ) {
  const double l = f_lam[ r ];
  if( ( l == 0 ) || ( f_rrow[ r ] < 0 ) )
   continue;
  pi[ f_rrow[ r ] ] -= f_sign * f_rsgn[ r ] * l;
  const double * a = f_A.data() + std::size_t( r ) * n;
  for( int k = 0 ; k < n ; ++k )
   gl[ k ] += a[ k ] * l;
  }

 std::vector< double > rc( numcols , 0 );
 for( int k = 0 ; k < n ; ++k )
  rc[ f_perm[ k ] ] = f_sign * gl[ k ];

 MILPSolver::write_dual_solution( pi , rc , solc );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ):
   f_max_nodes = std::max( value , 0 );
   return;
  case( intLogVerb ):
   log_verbosity = value;
   break;
  case( intFQWarmStart ):
   f_warm_start = bool( value );
   return;
  case( intFQEarlyPrune ):
   f_early_prune = bool( value );
   return;
  case( intFQIntBoundsAsRows ):
   if( bool( value ) != f_int_bounds_rows ) {
    f_int_bounds_rows = bool( value );
    f_dirty = true;
    }
   return;
  case( intFQMaxQPIter ):
   f_max_qp_iter = std::max( value , 1 );
   return;
  case( intFQPostSolve ):
   f_post_solve = bool( value );
   return;
  case( intFQProx ):
   if( bool( value ) != f_fq_prox ) {
    f_fq_prox = bool( value );
    f_dirty = true;
    }
   return;
  case( intFQMaxProxIter ):
   f_max_prox_iter = std::max( value , 1 );
   return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void FASTQPAMILPSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblMaxTime ):
   f_max_time = std::max( value , 0.0 );
   return;
  case( dblAbsAcc ):
   f_abs_acc = std::max( value , 0.0 );
   return;
  case( dblRelAcc ):
   f_rel_acc = std::max( value , 0.0 );
   return;
  case( dblUpCutOff ):
   f_up_cutoff = value;
   return;
  case( dblLwCutOff ):
   f_lw_cutoff = value;
   return;
  case( dblFAccSol ):
   if( value != f_feas_tol ) {
    f_feas_tol = std::max( value , 1e-12 );
    f_dirty = true;  // the empty rows are checked with it
    }
   return;
  case( dblFQOptTol ):
   f_opt_tol = std::max( value , 1e-14 );
   return;
  case( dblFQPostOptTol ):
   f_post_opt_tol = std::max( value , 1e-14 );
   return;
  case( dblFQEpsFactor ):
   value = std::clamp( value , 1e-12 , 1 - 1e-12 );
   if( value != f_eps_factor ) {
    f_eps_factor = value;
    f_prep = false;
    }
   return;
  case( dblFQDelta ):
   f_delta = std::clamp( value , 1e-3 , 1 - 1e-3 );
   return;
  case( dblFQGamma ):
   f_gamma = std::clamp( value , 1e-12 , 0.5 - 1e-12 );
   return;
  case( dblFQEta ):
   f_eta = std::max( value , 0.0 );
   return;
  case( dblFQPDTol ):
   value = std::max( value , 0.0 );
   if( value != f_pd_tol ) {
    f_pd_tol = value;
    f_dirty = true;  // the shift depends on it
    }
   return;
  case( dblFQProx ):
   value = std::max( value , 1e-12 );
   if( value != f_prox_rel ) {
    f_prox_rel = value;
    f_dirty = true;
    }
   return;
  case( dblFQProxTol ):
   f_prox_tol = std::max( value , 1e-16 );
   return;
  case( dblFQIntShift ):
   value = std::max( value , 1e-12 );
   if( value != f_int_shift ) {
    f_int_shift = value;
    f_dirty = true;
    }
   return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

int FASTQPAMILPSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intFQWarmStart ):
   return( 1 );
  case( intFQEarlyPrune ):
   return( 1 );
  case( intFQIntBoundsAsRows ):
   return( 0 );
  case( intFQMaxQPIter ):
   return( 1000 );
  case( intFQPostSolve ):
   return( 1 );
  case( intFQProx ):
   return( 1 );
  case( intFQMaxProxIter ):
   return( 100000 );
  }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblAbsAcc ):
   return( 1e-6 );
  case( dblFAccSol ):
   return( 1e-6 );
  case( dblFQOptTol ):
   return( 1e-5 );
  case( dblFQPostOptTol ):
   return( 1e-9 );
  case( dblFQEpsFactor ):
   return( 0.5 );
  case( dblFQDelta ):
   return( 0.5 );
  case( dblFQGamma ):
   return( 1e-4 );
  case( dblFQEta ):
   return( 1e-9 );
  case( dblFQPDTol ):
   return( 1e-12 );
  case( dblFQProx ):
   return( 1e-2 );
  case( dblFQProxTol ):
   return( 1e-9 );
  case( dblFQIntShift ):
   return( 0.1 );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int FASTQPAMILPSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ):
   return( f_max_nodes >= Inf< int >() ? Inf< int >() : int( f_max_nodes ) );
  case( intLogVerb ):
   return( log_verbosity );
  case( intFQWarmStart ):
   return( f_warm_start );
  case( intFQEarlyPrune ):
   return( f_early_prune );
  case( intFQIntBoundsAsRows ):
   return( f_int_bounds_rows );
  case( intFQMaxQPIter ):
   return( f_max_qp_iter );
  case( intFQPostSolve ):
   return( f_post_solve );
  case( intFQProx ):
   return( f_fq_prox );
  case( intFQMaxProxIter ):
   return( f_max_prox_iter );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double FASTQPAMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ):
   return( f_max_time );
  case( dblAbsAcc ):
   return( f_abs_acc );
  case( dblRelAcc ):
   return( f_rel_acc );
  case( dblUpCutOff ):
   return( f_up_cutoff );
  case( dblLwCutOff ):
   return( f_lw_cutoff );
  case( dblFAccSol ):
   return( f_feas_tol );
  case( dblFQOptTol ):
   return( f_opt_tol );
  case( dblFQPostOptTol ):
   return( f_post_opt_tol );
  case( dblFQEpsFactor ):
   return( f_eps_factor );
  case( dblFQDelta ):
   return( f_delta );
  case( dblFQGamma ):
   return( f_gamma );
  case( dblFQEta ):
   return( f_eta );
  case( dblFQPDTol ):
   return( f_pd_tol );
  case( dblFQProx ):
   return( f_prox_rel );
  case( dblFQProxTol ):
   return( f_prox_tol );
  case( dblFQIntShift ):
   return( f_int_shift );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type
FASTQPAMILPSolver::int_par_str2idx( const std::string & name ) const
{
 auto it = std::find( FQ_int_pars_str.begin() , FQ_int_pars_str.end() , name );
 if( it != FQ_int_pars_str.end() )
  return( intLastAlgParMRS + ( it - FQ_int_pars_str.begin() ) );

 return( MILPRelaxationSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FASTQPAMILPSolver::int_par_idx2str( idx_type idx ) const
{
 if( ( idx >= intLastAlgParMRS ) && ( idx < intLastAlgParFQ ) )
  return( FQ_int_pars_str[ idx - intLastAlgParMRS ] );

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type
FASTQPAMILPSolver::dbl_par_str2idx( const std::string & name ) const
{
 auto it = std::find( FQ_dbl_pars_str.begin() , FQ_dbl_pars_str.end() , name );
 if( it != FQ_dbl_pars_str.end() )
  return( dblLastAlgParMRS + ( it - FQ_dbl_pars_str.begin() ) );

 return( MILPRelaxationSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FASTQPAMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 if( ( idx >= dblLastAlgParMRS ) && ( idx < dblLastAlgParFQ ) )
  return( FQ_dbl_pars_str[ idx - dblLastAlgParMRS ] );

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- End File FASTQPAMILPSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
