/*--------------------------------------------------------------------------*/
/*------------------------ File PERMONMILPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the PERMONMILPSolver class, which implements the
 * MILPSolver interface for convex Quadratic Programs with linear
 * constraints using the solvers of PermonQP.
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
#include <mutex>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <Eigen/OrderingMethods>
#include <Eigen/SparseCore>
#include <Eigen/SparseQR>

#include <permonqps.h>

#include "PERMONMILPSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

static_assert( std::is_same_v< PetscScalar , double > ,
	       "PERMONMILPSolver needs PETSc built with real double scalars" );

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static const std::array< std::string , 1 > PERMON_int_pars_str = {
 "intPERMONWarmStart"
 };

static const std::array< std::string , 1 > PERMON_dbl_pars_str = {
 "dblPERMONRelTol"
 };

// the defaults of dblFAccSol and dblPERMONRelTol, tighter than the 1e-50
// and 1e-5 of PETSc, the latter leaving errors of that order relative to
// the norm of the linear term in the solution

static constexpr double PERMON_dflt_atol = 1e-9;
static constexpr double PERMON_dflt_rtol = 1e-9;

// the iteration limit of PermonQP when intMaxIter is not set, that of PETSc

static constexpr int PERMON_dflt_max_iter = 10000;

// the default of dblKKTTol: on a problem whose Hessian is singular along a
// direction of free variables, MPGP may drift along it to a point of norm
// 1e13 and stop there as converged, with a value that is only rounding
// noise; the check of the optimality conditions of MILPSolver turns such a
// solve into kError

static constexpr double PERMON_dflt_kkt_tol = 1e-6;

/*--------------------------------------------------------------------------*/
/*----------------------------- PERMONData ---------------------------------*/
/*--------------------------------------------------------------------------*/

// the objects of PETSc and PermonQP of one solve

struct PERMONMILPSolver::PERMONData
{

 Mat H = nullptr;    ///< Hessian, on the variables and the slacks
 Mat B = nullptr;    ///< [ A 0 ; C -I ]
 Vec rhs = nullptr;  ///< - g (PermonQP minimizes x' H x / 2 - rhs' x)
 Vec c = nullptr;    ///< [ b ; 0 ]
 Vec lb = nullptr;   ///< lower bounds of the variables and slacks
 Vec ub = nullptr;   ///< upper bounds of the variables and slacks
 Vec x = nullptr;    ///< the start, then the solution
 QP qp = nullptr;
 QPS qps = nullptr;

 // the data of the problem, kept between a load and the solve
 Eigen::SparseMatrix< double , Eigen::RowMajor , PetscInt > Hs , Bs;
 std::vector< double > vrhs , vc , vlb , vub;

 // destroys the objects; the caller holds permon_mutex()
 void destroy( void ) {
  QPSDestroy( &qps );
  QPDestroy( &qp );
  VecDestroy( &x );
  VecDestroy( &ub );
  VecDestroy( &lb );
  VecDestroy( &c );
  VecDestroy( &rhs );
  MatDestroy( &B );
  MatDestroy( &H );
  }

 // destroys the objects under permon_mutex()
 void free( void );

 ~PERMONData() { free(); }
 };

/*--------------------------------------------------------------------------*/
/*---------------------------- LOCAL FUNCTIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace
{

// the lock of every call to PETSc, which is not thread-safe, from all the
// PERMONMILPSolver of the process; it also guards permon_error

std::mutex & permon_mutex( void )
{
 static std::mutex mtx;
 return( mtx );
 }

// the message of the first error of PETSc since the last solve began

std::string permon_error;

// the handler of the errors of PETSc: it keeps the message of the error
// where it arises and returns its code, rather than printing it and
// aborting

PetscErrorCode permon_error_handler( MPI_Comm , int line , const char * fun ,
				     const char * file , PetscErrorCode n ,
				     PetscErrorType p , const char * mess ,
				     void * )
{
 if( ( p == PETSC_ERROR_INITIAL ) && permon_error.empty() )
  permon_error = std::string( fun ) + "() at " + file + ":" +
		 std::to_string( line ) + ": " + ( mess ? mess : "" );
 return( n );
 }

// starts PETSc and PERMON, unless the program has done it;
// the errors of PETSc then go to permon_error_handler(), PETSc does not
// catch the signals, and up to PERMON 3.26 (whose version is that of
// PETSc) the expansion step of MPGP (also the inner solver of SMALXE) is
// projcg unless the options of PETSc say otherwise: there, a proportioning
// step of the default one may leave the bounds, and MPGP may stop as
// converged at a point out of them

void permon_start( void )
{
 if( PermonInitialize( nullptr , nullptr , nullptr , nullptr ) )
  throw( std::runtime_error( "PERMONMILPSolver: PERMON cannot be started" ) );
 PetscPushErrorHandler( permon_error_handler , nullptr );
 PetscPopSignalHandler();
#if PETSC_VERSION_LT( 3 , 27 , 0 )
 for( const char * opt :
      { "-qps_mpgp_expansion_type" , "-smalxe_qps_mpgp_expansion_type" } ) {
  PetscBool set = PETSC_FALSE;
  PetscOptionsHasName( nullptr , nullptr , opt , &set );
  if( ! set )
   PetscOptionsSetValue( nullptr , opt , "projcg" );
  }
#endif
 }

// calls permon_start() once in the process, again only if it has thrown

void permon_initialize( void )
{
 [[maybe_unused]] static const bool started = ( permon_start() , true );
 }

// a sequential matrix of PETSc with the entries of a row-major one

PetscErrorCode
make_mat( const Eigen::SparseMatrix< double , Eigen::RowMajor ,
	  PetscInt > & S ,
	  Mat * M )
{
 PetscFunctionBeginUser;
 PetscCall( MatCreate( PETSC_COMM_SELF , M ) );
 PetscCall( MatSetSizes( *M , S.rows() , S.cols() , S.rows() , S.cols() ) );
 PetscCall( MatSetType( *M , MATSEQAIJ ) );
 PetscCall( MatSeqAIJSetPreallocationCSR( *M , S.outerIndexPtr() ,
					  S.innerIndexPtr() , S.valuePtr() ) );
 PetscFunctionReturn( PETSC_SUCCESS );
 }

// a sequential vector of PETSc with the given entries

PetscErrorCode make_vec( const std::vector< double > & v , Vec * V )
{
 PetscFunctionBeginUser;
 PetscCall( VecCreateSeq( PETSC_COMM_SELF , PetscInt( v.size() ) , V ) );
 PetscScalar * a;
 PetscCall( VecGetArray( *V , &a ) );
 std::copy( v.begin() , v.end() , a );
 PetscCall( VecRestoreArray( *V , &a ) );
 PetscFunctionReturn( PETSC_SUCCESS );
 }

// copies a vector of PETSc

PetscErrorCode get_vec( Vec V , std::vector< double > & v )
{
 PetscFunctionBeginUser;
 PetscInt n;
 PetscCall( VecGetSize( V , &n ) );
 const PetscScalar * a;
 PetscCall( VecGetArrayRead( V , &a ) );
 v.assign( a , a + n );
 PetscCall( VecRestoreArrayRead( V , &a ) );
 PetscFunctionReturn( PETSC_SUCCESS );
 }

// the point of [ l , u ] closest to v

double clamp( double v , double l , double u )
{
 return( std::max( l , std::min( v , u ) ) );
 }

// whether v is in [ l , u ] up to tol times the largest of 1 and the side

bool within( double v , double l , double u , double tol )
{
 return( ( v >= l - tol * std::max( 1.0 , std::abs( l ) ) ) &&
	 ( v <= u + tol * std::max( 1.0 , std::abs( u ) ) ) );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::PERMONData::free( void )
{
 const std::lock_guard< std::mutex > lock( permon_mutex() );
 destroy();
 }

/*--------------------------------------------------------------------------*/
/*------------------------- FACTORY MANAGEMENT -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( PERMONMILPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

PERMONMILPSolver::PERMONMILPSolver( void )
    : MILPRelaxationSolver() , d_pd( std::make_unique< PERMONData >() ) ,
      d_atol( PERMON_dflt_atol ) , d_rtol( PERMON_dflt_rtol )
{
 MILPRelaxationSolver::set_par( idx_type( dblKKTTol ) , PERMON_dflt_kkt_tol );
 }

/*--------------------------------------------------------------------------*/

PERMONMILPSolver::~PERMONMILPSolver() = default;

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( what );
 d_pd->free();
 d_x.clear();
 d_y.clear();
 d_z.clear();
 d_n = d_nf = d_neq = d_nin = 0;
 d_qp = DenseQP();
 d_row_used.clear();
 d_infeasible = false;
 d_row_pos.clear();
 d_status = 0;
 }

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::load_problem( void )
{
 // the layout of the previous problem, whose solution is moved to the new
 // one in the next solve [see previous_column_index()]
 d_prev_row_pos = d_row_pos;
 d_prev_n = d_n;

 // the solution, which clear_problem() of MILPSolver::load_problem() would
 // throw away, is kept for the warm start of the next solve
 auto x = std::move( d_x );

 MILPSolver::load_problem();
 d_pd->free();

 d_x = std::move( x );

 if( numquadrows > 0 )
  refuse( quad_rows_refusal() );

 if( ( int_vars > 0 ) && ( relax_int_vars == 0 ) )
  refuse( "PERMONMILPSolver::load_problem: integer "
	  "variables are only supported if relaxed "
	  "(intRelaxIntVars)" );

 make_data();
 f_changed = 0;

 d_status = 0;
 d_remap = true;

 }  // end( PERMONMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::make_data( void )
{
 d_n = numcols;
 d_sign = ( objsense == -1 ) ? -1 : 1;  // PermonQP minimizes

 // the variables that are not fixed, with the objective and the sides of
 // the rows on them, the fixed ones moved to the sides and to the linear
 // term [see MILPSolver::DenseQP]
 d_qp.sign = int( d_sign );
 d_qp.inf = PETSC_INFINITY;
 std::vector< double > shift , rl , ru;
 dense_qp_layout( d_qp , shift , rl , ru );
 dense_qp_vectors( d_qp , shift , rl , ru , false );
 const int nf = d_nf = d_qp.n;

 // the rows with a nonzero entry on a variable of d_qp
 d_row_used.assign( numrows , 0 );
 for( int k = 0 ; k < nf ; ++k ) {
  const int j = d_qp.col[ k ];
  for( int h = matbeg[ j ] ; h < matbeg[ j ] + matcnt[ j ] ; ++h )
   if( matval[ h ] != 0 )
    d_row_used[ matind[ h ] ] = 1;
  }

 // the rows with a slack and those that are not given to PermonQP
 layout( d_row_pos , d_neq , d_nin , d_infeasible );

 const int nt = nf + d_nin;   // the variables and the slacks
 const int ns = d_neq;        // the first row with a slack
 const int m = ns + d_nin;    // the equalities of PermonQP
 auto & pd = *d_pd;

 // the objective: c' x + sum_j q_j x_j^2 + sum_k ndq_k x_i x_j is
 // 1/2 x' H x + g' x with H_jj = 2 q_j and H_ij = H_ji = ndq_k, on the
 // variables of d_qp (the entries on a fixed one are in its linear term),
 // the slacks not being in it
 std::vector< Eigen::Triplet< double , PetscInt > > trp;
 auto add_H = [ & ]( int i , int j , double h ) {
  const int pi = d_qp.pos[ i ];
  const int pj = d_qp.pos[ j ];
  if( ( pi >= 0 ) && ( pj >= 0 ) )
   trp.emplace_back( pi , pj , h );
  };
 for( int j = 0 ; j < numcols ; ++j )
  if( q_objective[ j ] != 0 )
   add_H( j , j , d_sign * 2 * q_objective[ j ] );
 for( std::size_t k = 0 ; k < ndq_objective.size() ; ++k ) {
  const int i = ndq_rowind[ k ];
  const int j = ndq_colind[ k ];
  const double v = d_sign * ndq_objective[ k ];
  if( i == j )
   add_H( i , i , 2 * v );
  else {
   add_H( i , j , v );
   add_H( j , i , v );
   }
  }
 pd.Hs.resize( nt , nt );
 pd.Hs.setFromTriplets( trp.begin() , trp.end() );
 pd.Hs.prune( 0.0 );
 pd.Hs.makeCompressed();

 // the rows: [ A 0 ] x = b and [ C -I ] ( x , s ) = 0
 trp.clear();
 for( int k = 0 ; k < nf ; ++k ) {
  const int j = d_qp.col[ k ];
  for( int h = matbeg[ j ] ; h < matbeg[ j ] + matcnt[ j ] ; ++h ) {
   const int p = d_row_pos[ matind[ h ] ];
   if( ( p != kNoRow ) && ( matval[ h ] != 0 ) )
    trp.emplace_back( p >= 0 ? p : ns - p - 1 , k , matval[ h ] );
   }
  }
 for( int i = 0 ; i < d_nin ; ++i )
  trp.emplace_back( ns + i , nf + i , -1.0 );
 pd.Bs.resize( m , nt );
 pd.Bs.setFromTriplets( trp.begin() , trp.end() );
 pd.Bs.makeCompressed();

 // the right-hand sides, the bounds and the sides
 make_vectors();
 }

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::layout( std::vector< int > & row_pos , int & neq ,
			       int & nin , bool & infeasible ) const
{
 // the rows of d_qp whose two sides coincide are equalities, all the
 // others get a slack; a row of d_qp with no entry on its variables is
 // violated by the fixed ones, and it is not given to PermonQP, the
 // problem being infeasible unless the violation is within dblFAccSol
 row_pos.assign( numrows , kNoRow );
 neq = nin = 0;
 infeasible = false;
 for( int i = 0 ; i < numrows ; ++i ) {
  const int r = d_qp.rpos[ i ];
  if( r < 0 )
   continue;
  const double lo = d_qp.rl[ r ];
  const double hi = d_qp.ru[ r ];
  if( ! d_row_used[ i ] )
   infeasible |= ! within( 0 , lo , hi , d_atol );
  else
   if( lo == hi )
    row_pos[ i ] = neq++;
   else
    row_pos[ i ] = -( ++nin );
  }
 }

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::make_vectors( void )
{
 const int nf = d_nf;
 const int nt = nf + d_nin;
 const int m = d_neq + d_nin;
 auto & pd = *d_pd;

 // PermonQP is given rhs = - g, the slacks are not in the objective
 pd.vrhs.assign( nt , 0 );
 for( int k = 0 ; k < nf ; ++k )
  pd.vrhs[ k ] = - d_qp.f[ k ];

 // the bounds and the sides of d_qp are already within PETSC_INFINITY
 pd.vc.assign( m , 0 );
 pd.vlb.resize( nt );
 pd.vub.resize( nt );
 std::copy( d_qp.lb.begin() , d_qp.lb.end() , pd.vlb.begin() );
 std::copy( d_qp.ub.begin() , d_qp.ub.end() , pd.vub.begin() );
 for( int i = 0 ; i < numrows ; ++i ) {
  const int p = d_row_pos[ i ];
  if( p == kNoRow )
   continue;
  const int r = d_qp.rpos[ i ];
  if( p >= 0 )
   pd.vc[ p ] = d_qp.rl[ r ];
  else {
   pd.vlb[ nf - p - 1 ] = d_qp.rl[ r ];
   pd.vub[ nf - p - 1 ] = d_qp.ru[ r ];
   }
  }
 }

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::update_data( void )
{
 // the objects of PermonQP are made anew at each solve: the vectors are
 // written again, and so are the matrices if the sense has changed, a
 // variable has become or stopped being fixed or a row has changed place
 if( ! refresh_dense_qp( d_qp ) ) {
  make_data();
  return;
  }
 std::vector< int > row_pos;
 int neq , nin;
 bool infeasible;
 layout( row_pos , neq , nin , infeasible );
 if( row_pos != d_row_pos ) {
  make_data();
  return;
  }
 d_infeasible = infeasible;
 make_vectors();
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR SOLVING THE MODEL -----------------------*/
/*--------------------------------------------------------------------------*/

int PERMONMILPSolver::guts_of_compute( void )
{
 // the data changed in place since the last solve [see updates_in_place()]
 if( f_changed ) {
  update_data();
  f_changed = 0;
  }

 auto & pd = *d_pd;
 const int nf = d_nf;
 const int nt = nf + d_nin;
 const int ns = d_neq;
 const int m = ns + d_nin;

 // the fixed variables violate a row
 if( d_infeasible ) {
  d_status = int( KSP_DIVERGED_BREAKDOWN );
  return( sol_status = kInfeasible );
  }

 // the solution of all the variables out of that of PermonQP, and its
 // value
 auto finish = [ & ]( const std::vector< double > & xt ) {
  d_x = dense_qp_x( d_qp , xt.data() );
  d_fval = d_qp.fconst;
  for( int k = 0 ; k < nf ; ++k ) {
   d_fval -= pd.vrhs[ k ] * xt[ k ];
   for( decltype( pd.Hs )::InnerIterator it( pd.Hs , k ) ; it ; ++it )
    d_fval += xt[ k ] * it.value() * xt[ it.col() ] / 2;
   }
  };

 // a problem whose variables all have equal bounds (those of d_qp when
 // the variables are all fixed [see MILPSolver::DenseQP], or none) is
 // solved here, PermonQP needing some that are not fixed: the rows have
 // multiplier 0, and the bounds those out of H x - rhs + z = 0
 if( std::equal( pd.vlb.begin() , pd.vlb.begin() + nf , pd.vub.begin() ) ) {
  std::vector< double > xt( nt , 0 );
  std::copy_n( pd.vlb.begin() , nf , xt.begin() );
  bool feas = true;
  for( int i = 0 ; i < m ; ++i ) {
   double r = 0;
   for( decltype( pd.Bs )::InnerIterator it( pd.Bs , i ) ; it ; ++it )
    if( it.col() < nf )
     r += it.value() * xt[ it.col() ];
   if( i < ns )
    feas &= within( r , pd.vc[ i ] , pd.vc[ i ] , d_atol );
   else {
    feas &= within( r , pd.vlb[ nf + i - ns ] , pd.vub[ nf + i - ns ] ,
		    d_atol );
    xt[ nf + i - ns ] = r;
    }
   }
  if( ! feas ) {
   d_status = int( KSP_DIVERGED_BREAKDOWN );
   return( sol_status = kInfeasible );
   }
  d_y.assign( m , 0 );
  d_z.assign( nt , 0 );
  for( int k = 0 ; k < nf ; ++k ) {
   d_z[ k ] = pd.vrhs[ k ];
   for( decltype( pd.Hs )::InnerIterator it( pd.Hs , k ) ; it ; ++it )
    d_z[ k ] -= it.value() * xt[ it.col() ];
   }
  finish( xt );
  d_remap = false;
  d_status = int( KSP_CONVERGED_ATOL );
  return( sol_status = kOK );
  }

 // the solution of the previous problem is moved to the columns that are
 // still there, the new ones at 0
 if( d_remap && ( ! d_x.empty() ) && ( int( d_x.size() ) == d_prev_n ) ) {
  std::vector< double > x( d_n , 0 );
  for( int j = 0 ; j < d_n ; ++j )
   if( const int pj = previous_column_index( j ); pj >= 0 )
    x[ j ] = d_x[ pj ];
  d_x = std::move( x );
  }
 d_remap = false;

 // the start: the previous solution, or 0, in the bounds, and each slack
 // at the value of its row there
 std::vector< double > x0( nt , 0 );
 const bool warm = d_warm_start && ( int( d_x.size() ) == d_n );
 for( int k = 0 ; k < nf ; ++k )
  x0[ k ] = clamp( warm ? d_x[ d_qp.col[ k ] ] : 0 , pd.vlb[ k ] ,
		   pd.vub[ k ] );
 for( int i = 0 ; i < d_nin ; ++i ) {
  double r = 0;
  for( decltype( pd.Bs )::InnerIterator it( pd.Bs , ns + i ) ; it ; ++it )
   if( it.col() < nf )
    r += it.value() * x0[ it.col() ];
  x0[ nf + i ] = clamp( r , pd.vlb[ nf + i ] , pd.vub[ nf + i ] );
  }

 const std::lock_guard< std::mutex > lock( permon_mutex() );
 permon_initialize();

 const bool hasbox =
   std::any_of( pd.vlb.begin() , pd.vlb.end() ,
		[]( double v ) { return( v > PETSC_NINFINITY ); } ) ||
   std::any_of( pd.vub.begin() , pd.vub.end() ,
		[]( double v ) { return( v < PETSC_INFINITY ); } );

 // the objects of PETSc and PermonQP, made anew at each solve
 auto setup = [ & ]( void ) -> PetscErrorCode {
  PetscFunctionBeginUser;
  pd.destroy();
  PetscCall( make_mat( pd.Hs , &pd.H ) );
  PetscCall( make_vec( pd.vrhs , &pd.rhs ) );
  PetscCall( make_vec( x0 , &pd.x ) );
  PetscCall( QPCreate( PETSC_COMM_SELF , &pd.qp ) );
  PetscCall( QPSetOperator( pd.qp , pd.H ) );
  PetscCall( QPSetRhs( pd.qp , pd.rhs ) );
  PetscCall( QPSetInitialVector( pd.qp , pd.x ) );
  if( m > 0 ) {
   PetscCall( make_mat( pd.Bs , &pd.B ) );
   PetscCall( make_vec( pd.vc , &pd.c ) );
   PetscCall( QPSetEq( pd.qp , pd.B , pd.c ) );
   }
  if( hasbox ) {
   PetscCall( make_vec( pd.vlb , &pd.lb ) );
   PetscCall( make_vec( pd.vub , &pd.ub ) );
   PetscCall( QPSetBox( pd.qp , nullptr , pd.lb , pd.ub ) );
   }
  PetscCall( QPSetFromOptions( pd.qp ) );
  PetscCall( QPSCreate( PETSC_COMM_SELF , &pd.qps ) );
  PetscCall( QPSSetQP( pd.qps , pd.qp ) );
  PetscCall( QPSSetFromOptions( pd.qps ) );
  // SMALXE takes its penalty and the parameter of its multiplier update as
  // multiples of the largest eigenvalue of the Hessian, and with a zero one
  // (a Linear Program) the penalty is zero and the set up fails; the scale
  // is then 1
  if( pd.Hs.nonZeros() == 0 )
   PetscCall( QPSSMALXESetOperatorMaxEigenvalue( pd.qps , 1 ) );
  // the tolerances, given again after the set up, which gives those of the
  // method (the inner solver of SMALXE takes the first ones); no divergence
  // test, which stops a solve whose first residual is small (e.g., one
  // started from a nearly optimal point) as soon as a later one is some
  // orders of magnitude larger: the test is rnorm >= divtol * || b ||,
  // which with a finite divtol is always true if b = 0 (e.g., the primal
  // master of the level stabilization with no linear part), and never with
  // an infinite one, whose product with 0 is NaN
  const PetscInt maxit =
    d_max_iter < Inf< int >() ? d_max_iter : PERMON_dflt_max_iter;
  const PetscReal nodiv = Inf< PetscReal >();
  PetscCall( QPSSetTolerances( pd.qps , d_rtol , d_atol , nodiv , maxit ) );
  PetscCall( QPSSetUp( pd.qps ) );
  PetscCall( QPSSetTolerances( pd.qps , d_rtol , d_atol , nodiv , maxit ) );
  PetscFunctionReturn( PETSC_SUCCESS );
  };

 // the solve, the solution and the multipliers
 auto solve = [ & ]( void ) -> PetscErrorCode {
  PetscFunctionBeginUser;
  PetscCall( QPSSolve( pd.qps ) );
  KSPConvergedReason reason;
  PetscCall( QPSGetConvergedReason( pd.qps , &reason ) );
  d_status = int( reason );
  PetscInt its;
  PetscCall( QPSGetIterationNumber( pd.qps , &its ) );
  elapsed_iter += long( its );
  if( d_status <= 0 )
   PetscFunctionReturn( PETSC_SUCCESS );

  Vec xs;
  PetscCall( QPGetSolutionVector( pd.qp , &xs ) );
  std::vector< double > xt;
  PetscCall( get_vec( xs , xt ) );

  // the multipliers z = lub - llb of the bounds
  d_z.assign( nt , 0 );
  if( hasbox ) {
   PetscCall( QPComputeMissingBoxMultipliers( pd.qp ) );
   QPC qpc;
   PetscCall( QPGetQPC( pd.qp , &qpc ) );
   Vec llb = nullptr , lub = nullptr;
   if( qpc )
    PetscCall( QPCBoxGetMultipliers( qpc , &llb , &lub ) );
   std::vector< double > v;
   if( lub ) {
    PetscCall( get_vec( lub , v ) );
    for( int j = 0 ; j < nt ; ++j )
     d_z[ j ] += v[ j ];
    }
   if( llb ) {
    PetscCall( get_vec( llb , v ) );
    for( int j = 0 ; j < nt ; ++j )
     d_z[ j ] -= v[ j ];
    }
   }

  // PermonQP keeps the multipliers lambda of the rows only as B' lambda,
  // hence they are computed here from H x - rhs + B' lambda + z = 0: the
  // row C_i x - s_i = 0 of a slack has lambda_i = z of the slack, and the
  // equalities the least squares solution of
  // A' lambda_A = rhs - H x - z - C' lambda_C on x
  d_y.assign( m , 0 );
  for( int i = 0 ; i < d_nin ; ++i )
   d_y[ ns + i ] = d_z[ nf + i ];
  if( ns > 0 ) {
   Eigen::VectorXd v( nf );
   for( int j = 0 ; j < nf ; ++j )
    v[ j ] = pd.vrhs[ j ] - d_z[ j ];
   for( int i = 0 ; i < nf ; ++i )
    for( decltype( pd.Hs )::InnerIterator it( pd.Hs , i ) ; it ; ++it )
     v[ i ] -= it.value() * xt[ it.col() ];
   std::vector< Eigen::Triplet< double > > trp;
   for( int i = 0 ; i < m ; ++i )
    for( decltype( pd.Bs )::InnerIterator it( pd.Bs , i ) ; it ; ++it )
     if( it.col() < nf ) {
      if( i < ns )
       trp.emplace_back( int( it.col() ) , i , it.value() );
      else
       v[ it.col() ] -= it.value() * d_y[ i ];
      }
   Eigen::SparseMatrix< double > At( nf , ns );
   At.setFromTriplets( trp.begin() , trp.end() );
   At.makeCompressed();
   Eigen::SparseQR< Eigen::SparseMatrix< double > ,
		    Eigen::COLAMDOrdering< int > >
     qr( At );
   if( qr.info() != Eigen::Success )
    PetscFunctionReturn( PETSC_ERR_LIB );
   const Eigen::VectorXd y = qr.solve( v );
   for( int i = 0 ; i < ns ; ++i )
    d_y[ i ] = y[ i ];
   }

  finish( xt );
  PetscFunctionReturn( PETSC_SUCCESS );
  };

 d_status = 0;
 permon_error.clear();
 if( timed( ePhaseSetup , setup ) || timed( ePhaseSolve , solve ) ) {
  if( f_log && ( log_verbosity > 0 ) )
   *f_log << "PERMONMILPSolver: error of PETSc in " << permon_error
	  << std::endl;
  d_status = 0;
  pd.destroy();
  return( sol_status = kError );
  }

 if( d_status > 0 )
  sol_status = kOK;
 else
  sol_status = ( d_status == int( KSP_DIVERGED_ITS ) ) ? kStopIter : kError;

 return( sol_status );

 }  // end( PERMONMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

bool PERMONMILPSolver::solved( void ) const
{
 return( d_status > 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

Solver::OFValue PERMONMILPSolver::get_lb( void )
{
 if( solved() )
  return( d_sign * d_fval + constant_value );

 if( sol_status == kInfeasible )
  return( objsense == -1 ? -Inf< OFValue >() : Inf< OFValue >() );

 return( -Inf< OFValue >() );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue PERMONMILPSolver::get_ub( void )
{
 if( solved() )
  return( d_sign * d_fval + constant_value );

 if( sol_status == kInfeasible )
  return( objsense == -1 ? -Inf< OFValue >() : Inf< OFValue >() );

 return( Inf< OFValue >() );
 }

/*--------------------------------------------------------------------------*/

bool PERMONMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue PERMONMILPSolver::get_var_value( void )
{
 return( objsense == -1 ? get_lb() : get_ub() );
 }

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! solved() )
  throw( std::logic_error( "PERMONMILPSolver::get_var_solution: "
			   "no solution available" ) );

 MILPSolver::write_var_solution( d_x , solc );
 }

/*--------------------------------------------------------------------------*/

bool PERMONMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

bool PERMONMILPSolver::is_dual_feasible( void )
{
 return( solved() );
 }

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 if( ! solved() )
  throw( std::logic_error( "PERMONMILPSolver::get_dual_solution: "
			   "no solution available" ) );

 // H x + g + A' y + C' y_C = 0 for the problem PermonQP minimizes, the
 // multiplier y_C of the row C x - s = 0 of a slack being that of the
 // row of the Block (which equals the z of the bounds of the slack): the
 // multipliers of the problem of the Block are - y for a minimization and
 // y for a maximization, whose Objective PermonQP has been given negated;
 // a row that is not given to PermonQP has multiplier 0
 std::vector< double > pi( d_row_pos.size() , 0 );
 for( std::size_t i = 0 ; i < d_row_pos.size() ; ++i )
  if( const int p = d_row_pos[ i ] ; p != kNoRow )
   pi[ i ] = -d_sign * d_y[ p >= 0 ? p : d_neq - p - 1 ];

 // the multiplier of the bounds of a fixed variable is the component of
 // the gradient of the Lagrangian on it [see MILPSolver::DenseQP]
 std::vector< double > rc( d_n , 0 );
 for( int k = 0 ; k < d_nf ; ++k )
  rc[ d_qp.col[ k ] ] = -d_sign * d_z[ k ];
 dense_qp_fixed_rc( d_qp , d_x , pi , rc );

 MILPSolver::write_dual_solution( pi , rc , solc );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR HANDLING THE PARAMETERS -------------------*/
/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ):
   d_max_iter = std::max( value , 1 );
   return;
  case( intPERMONWarmStart ):
   d_warm_start = bool( value );
   return;
  case( intLogVerb ):  // the base class does not keep it
   log_verbosity = value;
   break;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void PERMONMILPSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblFAccSol ):
   d_atol = value;
   return;
  case( dblPERMONRelTol ):
   d_rtol = value;
   return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

int PERMONMILPSolver::get_dflt_int_par( idx_type par ) const
{
 if( par == intPERMONWarmStart )
  return( 1 );

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double PERMONMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblFAccSol ):
   return( PERMON_dflt_atol );
  case( dblPERMONRelTol ):
   return( PERMON_dflt_rtol );
  case( dblKKTTol ):
   return( PERMON_dflt_kkt_tol );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int PERMONMILPSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ):
   return( d_max_iter );
  case( intPERMONWarmStart ):
   return( d_warm_start );
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double PERMONMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblFAccSol ):
   return( d_atol );
  case( dblPERMONRelTol ):
   return( d_rtol );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type
PERMONMILPSolver::int_par_str2idx( const std::string & name ) const
{
 auto it =
   std::find( PERMON_int_pars_str.begin() , PERMON_int_pars_str.end() , name );
 if( it != PERMON_int_pars_str.end() )
  return( intLastAlgParMRS + ( it - PERMON_int_pars_str.begin() ) );

 return( MILPRelaxationSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PERMONMILPSolver::int_par_idx2str( idx_type idx ) const
{
 if( ( idx >= intLastAlgParMRS ) && ( idx < intLastAlgParPERMON ) )
  return( PERMON_int_pars_str[ idx - intLastAlgParMRS ] );

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type
PERMONMILPSolver::dbl_par_str2idx( const std::string & name ) const
{
 auto it =
   std::find( PERMON_dbl_pars_str.begin() , PERMON_dbl_pars_str.end() , name );
 if( it != PERMON_dbl_pars_str.end() )
  return( dblLastAlgParMRS + ( it - PERMON_dbl_pars_str.begin() ) );

 return( MILPRelaxationSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & PERMONMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 if( ( idx >= dblLastAlgParMRS ) && ( idx < dblLastAlgParPERMON ) )
  return( PERMON_dbl_pars_str[ idx - dblLastAlgParMRS ] );

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- End File PERMONMILPSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
