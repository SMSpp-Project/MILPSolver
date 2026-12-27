/*--------------------------------------------------------------------------*/
/*-------------------- File FASTQPARelaxationSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the FASTQPARelaxationSolver class, which gives the
 * nodes of the tree of FASTQPAMILPSolver one at a time to a
 * branch-and-bound driver, and of the FASTQPARelaxationSolverState class.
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
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>

#include "AbstractChange.h"

#include "FASTQPARelaxationSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------- FACTORY MANAGEMENT -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( FASTQPARelaxationSolver );

SMSpp_insert_in_factory_cpp_0( FASTQPARelaxationSolverState );

/*--------------------------------------------------------------------------*/
/*------------------ METHODS OF FASTQPARelaxationSolverState ---------------*/
/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolverState::deserialize(
					      const netCDF::NcGroup & group )
{
 auto da = group.getAtt( "FQRS_Depth" );
 if( da.isNull() )
  throw( std::logic_error( "FASTQPARelaxationSolverState::deserialize: "
			   "FQRS_Depth not found" ) );
 da.getValues( & depth );

 lam.clear();
 act.clear();
 auto ns = group.getDim( "FQRS_NumSlots" );
 auto nr = group.getDim( "FQRS_NumRows" );
 if( ns.isNull() || nr.isNull() )
  return;
 const auto S = ns.getSize();
 const auto m = nr.getSize();
 lam.assign( S , std::vector< double >( m , 0 ) );
 act.assign( S , std::vector< char >( m , 0 ) );
 if( m == 0 )
  return;

 auto vl = group.getVar( "FQRS_Lam" );
 auto va = group.getVar( "FQRS_Act" );
 if( vl.isNull() || va.isNull() )
  throw( std::logic_error( "FASTQPARelaxationSolverState::deserialize: "
			   "FQRS_Lam or FQRS_Act not found" ) );
 std::vector< signed char > a( m );
 for( std::size_t s = 0 ; s < S ; ++s ) {
  vl.getVar( { s , 0 } , { 1 , m } , lam[ s ].data() );
  va.getVar( { s , 0 } , { 1 , m } , a.data() );
  for( std::size_t r = 0 ; r < m ; ++r )
   act[ s ][ r ] = char( a[ r ] );
  }
 }

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolverState::serialize( netCDF::NcGroup & group ) const
{
 State::serialize( group );

 group.putAtt( "FQRS_Depth" , netCDF::NcInt() , depth );
 const std::size_t S = lam.size();
 const std::size_t m = S ? lam.front().size() : 0;
 auto ns = group.addDim( "FQRS_NumSlots" , S );
 auto nr = group.addDim( "FQRS_NumRows" , m );
 if( ( S == 0 ) || ( m == 0 ) )
  return;

 auto vl = group.addVar( "FQRS_Lam" , netCDF::NcDouble() , { ns , nr } );
 auto va = group.addVar( "FQRS_Act" , netCDF::NcByte() , { ns , nr } );
 std::vector< signed char > a( m );
 for( std::size_t s = 0 ; s < S ; ++s ) {
  vl.putVar( { s , 0 } , { 1 , m } , lam[ s ].data() );
  for( std::size_t r = 0 ; r < m ; ++r )
   a[ r ] = ( s < act.size() ) && ( r < act[ s ].size() ) ? act[ s ][ r ]
							    : 0;
  va.putVar( { s , 0 } , { 1 , m } , a.data() );
  }
 }

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

FASTQPARelaxationSolver::FASTQPARelaxationSolver( void )
 : FASTQPAMILPSolver()
{ }

/*--------------------------------------------------------------------------*/

FASTQPARelaxationSolver::~FASTQPARelaxationSolver() = default;

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::set_Block( Block * block )
{
 if( block != f_Block ) {
  v_fix.clear();
  m_side.clear();
  f_pending.reset();
  f_kind = 0;
  }
 FASTQPAMILPSolver::set_Block( block );
 }

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::clear_problem( unsigned int what )
{
 FASTQPAMILPSolver::clear_problem( what );
 f_order_ok = false;
 f_valid = -1;
 f_kind = 0;
 }

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::load_problem( void )
{
 FASTQPAMILPSolver::load_problem();
 f_order_ok = false;
 f_valid = -1;
 f_kind = 0;
 }

/*--------------------------------------------------------------------------*/

State * FASTQPARelaxationSolver::get_State( void ) const
{
 if( ( f_kind == 0 ) || ( f_valid < f_d ) )
  return( nullptr );

 auto st = new FASTQPARelaxationSolverState();
 st->depth = f_d;
 const int S = ( ( f_kind == 2 ) && ( f_valid > f_d ) ) ? 2 : 1;
 for( int s = 0 ; s < S ; ++s ) {
  st->lam.push_back( f_P.lam[ f_d + s ] );
  st->act.push_back( f_P.act[ f_d + s ] );
  }
 return( st );
 }

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::put_State( const State & state )
{
 const auto st = dynamic_cast< const FASTQPARelaxationSolverState * >(
								    & state );
 if( ( ! st ) || ( st->depth < 0 ) || st->lam.empty() ||
     ( st->lam.size() != st->act.size() ) )
  return;
 f_pending = std::make_unique< FASTQPARelaxationSolverState >( *st );
 }

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::put_State( State && state )
{
 auto st = dynamic_cast< FASTQPARelaxationSolverState * >( & state );
 if( ( ! st ) || ( st->depth < 0 ) || st->lam.empty() ||
     ( st->lam.size() != st->act.size() ) )
  return;
 f_pending = std::make_unique< FASTQPARelaxationSolverState >(
							     std::move( *st ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF RelaxationSolver -------------------------*/
/*--------------------------------------------------------------------------*/

Change * FASTQPARelaxationSolver::apply( Change * chg , bool doUndo )
{
 if( ! chg )
  return( nullptr );

 // a GroupChange is applied by its parts, the undos composed in reverse
 if( auto grp = dynamic_cast< GroupChange * >( chg ) ) {
  GroupChange * undo = doUndo ? new GroupChange() : nullptr;
  try {
   for( auto sub : grp->sub_Changes() )
    if( auto u = apply( sub , doUndo ) ; u && undo )
     undo->add_front( u );
   }
  catch( ... ) {
   delete undo;
   throw;
   }
  return( undo );
  }

 const auto ac = dynamic_cast< AbstractChange * >( chg );
 if( ! ac )
  return( chg->apply( f_Block , doUndo ) );
 const int type = ac->get_type();
 if( ( type != AbstractChange::eFixX ) &&
     ( type != AbstractChange::eUnfixX ) &&
     ( type != AbstractChange::eChgLB ) &&
     ( type != AbstractChange::eChgUB ) )
  return( ac->apply( f_Block , doUndo ) );  // not a branching: to the Block

 if( ac->get_paths().empty() )
  throw( std::invalid_argument( "FASTQPARelaxationSolver::apply: the "
				"Change has no path" ) );
 const ColVariable * var =
  ac->get_paths()[ 0 ].get_element< ColVariable >( f_Block );
 if( ! var )
  throw( std::invalid_argument( "FASTQPARelaxationSolver::apply: the "
				"variable of the Change is not in the "
				"Block" ) );
 if( ! var->is_integer() )
  throw( std::invalid_argument( "FASTQPARelaxationSolver::apply: the "
				"bounds of the continuous variable " +
				column_of( var ) + " cannot be changed" ) );

 const auto & data = ac->get_data();
 const auto undo = [ & ]( int utype , std::vector< double > udata )
  -> Change * {
  if( ! doUndo )
   return( nullptr );
  return( new AbstractChange( utype , std::move( udata ) ,
			      ac->get_paths() ) );
  };

 if( type == AbstractChange::eUnfixX ) {
  if( v_fix.empty() || ( v_fix.back().first != var ) )
   throw( std::invalid_argument( "FASTQPARelaxationSolver::apply: the "
				 "variable " + column_of( var ) +
				 " is not the last one fixed" ) );
  const double old = v_fix.back().second;
  v_fix.pop_back();
  return( undo( AbstractChange::eFixX , { old } ) );
  }

 if( data.empty() )
  throw( std::invalid_argument( "FASTQPARelaxationSolver::apply: the "
				"Change has no value" ) );

 if( type == AbstractChange::eFixX ) {
  check_order( var , int( v_fix.size() ) , "fixed" );
  v_fix.emplace_back( var , data[ 0 ] );
  return( undo( AbstractChange::eUnfixX , {} ) );
  }

 // a bound: the side, whose kind is that of the bound unless the Change
 // (an undo) gives it
 check_order( var , int( v_fix.size() ) , "bounded" );
 const bool ub = ( type == AbstractChange::eChgUB );
 Side & s = m_side[ var ];
 const Side old = s;
 if( ub )
  s.hi = data[ 0 ];
 else
  s.lo = data[ 0 ];
 s.kind = ( data.size() > 1 ) ? char( data[ 1 ] ) : char( ub ? 1 : 2 );
 if( ( s.kind == 0 ) && ( s.lo == - Inf< double >() ) &&
     ( s.hi == Inf< double >() ) )
  m_side.erase( var );
 return( undo( type , { ub ? old.hi : old.lo , double( old.kind ) } ) );

 }  // end( FASTQPARelaxationSolver::apply )

/*--------------------------------------------------------------------------*/

std::vector< Change * > FASTQPARelaxationSolver::branch( void )
{
 std::vector< Change * > out;
 if( ( f_kind == 0 ) || f_empty )
  return( out );

 const bool lfa = local_fixing_allowed();
 const auto path = [ this ]( int k ) {
  return( std::vector< AbstractPath >{
	   AbstractPath( variable_with_index( f_perm[ k ] ) , f_Block ) } );
  };

 // the two sides of x_k, the near one first [see next_child()], each
 // after the fixing x_d = r if there is one
 const auto sides = [ & ]( int k , bool fix ) {
  const bool both = f_P.dn_open[ k ] && f_P.up_open[ k ];
  const bool down_first = both ? ( f_P.v[ k ] - f_P.dn[ k ] <=
				   f_P.up[ k ] - f_P.v[ k ] )
			       : bool( f_P.dn_open[ k ] );
  for( int h = 0 ; h < 2 ; ++h ) {
   const bool down = ( h == 0 ) == down_first;
   if( down ? ( ! f_P.dn_open[ k ] ) : ( ! f_P.up_open[ k ] ) )
    continue;
   Change * bnd = new AbstractChange(
			down ? AbstractChange::eChgUB : AbstractChange::eChgLB ,
			{ down ? f_P.dn[ k ] : f_P.up[ k ] } , path( k ) );
   if( ! fix ) {
    out.push_back( bnd );
    continue;
    }
   auto g = new GroupChange();
   g->add( new AbstractChange( AbstractChange::eFixX , { f_r } ,
			       path( f_d ) ) );
   g->add( bnd );
   out.push_back( g );
   }
  };

 if( f_kind == 1 ) {  // x_d is free: its two sides
  if( ( f_d < f_n1 ) && ! ( lfa && f_pt_pruned ) )
   sides( f_d , false );
  return( out );
  }

 // a side: the children of its point, then its tail
 const bool leaf = ( f_d + 1 == f_n1 );
 if( leaf && f_pt_unsolved )
  out.push_back( new AbstractChange( AbstractChange::eFixX , { f_r } ,
				     path( f_d ) ) );
 if( ( ! leaf ) && ! ( lfa && f_pt_pruned ) )
  sides( f_d + 1 , true );
 if( ( ! f_tail_empty ) && ! ( lfa && f_tail_cut ) )
  out.push_back( new AbstractChange(
		   f_sk == 1 ? AbstractChange::eChgUB : AbstractChange::eChgLB ,
		   { f_sk == 1 ? f_r - 1 : f_r + 1 } , path( f_d ) ) );
 return( out );

 }  // end( FASTQPARelaxationSolver::branch )

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::set_global_information( GlobalInformation * gi )
{
 f_lfa_cell = nullptr;
 f_lfa_cells.reset();
 f_dd_cells.reset();
 RelaxationSolver::set_global_information( gi );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FASTQPARelaxationSolver::get_true_lb( void )
{
 if( ! f_has_sol )
  return( - Inf< OFValue >() );
 return( constant_value + f_sign * f_UB );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FASTQPARelaxationSolver::get_true_ub( void )
{
 if( ! f_has_sol )
  return( Inf< OFValue >() );
 return( constant_value + f_sign * f_UB );
 }

/*--------------------------------------------------------------------------*/

Solution * FASTQPARelaxationSolver::get_true_solution( Configuration * solc )
{
 if( ! f_has_sol )
  return( nullptr );

 // the Block is given back also if writing the solution throws
 BlockLock lck( f_Block , f_id );
 if( ! lck )
  throw( std::runtime_error( "FASTQPARelaxationSolver::get_true_solution: "
			     "unable to lock the Block" ) );
 get_true_var_solution( solc );
 auto solution = f_Block->get_Solution( solc , false );
 lck.unlock();
 return( solution );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

int FASTQPARelaxationSolver::guts_of_compute( void )
{
 // the algorithm is all here, not in a library
 PhaseTimer timer( *this , ePhaseSolve );

 const auto t0 = std::chrono::steady_clock::now();
 f_kind = 0;
 f_empty = f_pt_pruned = f_pt_unsolved = f_tail_cut = false;
 f_tail_empty = true;

 const bool fresh = f_dirty || ( ! f_prep );
 if( const int st = prepare_search( t0 ) ; st != kOK ) {
  f_pending.reset();
  return( f_status = st );
  }
 if( fresh || ( ! f_order_ok ) ) {
  f_order_ok = false;
  sync_order();
  f_valid = -1;
  }

 double upcut , lwcut;
 internal_cutoffs( upcut , lwcut );

 materialize();
 f_P.UB = upcut;

 const int n1 = f_n1;
 const int d = int( v_fix.size() );
 Side s;
 if( d < n1 )
  if( const auto it = m_side.find( variable_with_index( f_perm[ d ] ) ) ;
      it != m_side.end() )
   s = it->second;

 const bool lfa = local_fixing_allowed();
 int stop = kOK;
 double bound;
 f_d = d;

 if( ( d == n1 ) || ( s.kind == 0 ) ) {  // x_d free, or a leaf
  f_kind = 1;
  const long uns = f_P.unsolved;
  bound = eval_node( f_P , d , ( d > 0 ) && f_warm_start , false );
  if( d == 0 )
   f_root_it = f_qp_it;
  if( f_P.unbounded ) {
   f_kind = 0;
   f_LB = f_UB = - Inf< double >();
   return( f_status = kUnbounded );
   }
  f_empty = ( bound == Inf< double >() );
  f_pt_pruned = ( bound >= cut( f_P ) );
  if( ( d < n1 ) && ( ! f_empty ) )
   setup_children( f_P , d );
  if( ( d == n1 ) && ( f_P.unsolved > uns ) && ( ! f_P.accepted ) )
   stop = kLowPrecision;
  }
 else {  // a side of x_d, evaluated at its point closest to v_d
  f_kind = 2;
  f_sk = s.kind;
  f_lo = std::max( s.lo , f_ilo[ d ] );
  f_hi = std::min( s.hi , f_ihi[ d ] );
  if( f_lo > f_hi ) {
   f_empty = true;
   bound = Inf< double >();
   }
  else {
   f_r = ( f_sk == 1 ) ? f_hi : f_lo;
   if( ! std::isfinite( f_r ) )
    throw( std::invalid_argument( "FASTQPARelaxationSolver::compute: the "
				  "side of the variable " +
				  column_of( variable_with_index(
					       f_perm[ d ] ) ) +
				  " has no finite end" ) );
   make_child( f_P , d , f_r );
   f_valid = d + 1;
   const long uns = f_P.unsolved;
   const double lbc = eval_node( f_P , d + 1 , f_warm_start , false );
   const bool leaf = ( d + 1 == n1 );
   f_empty = ( lbc == Inf< double >() );  // empty, by convexity
   f_pt_pruned = ( lbc >= cut( f_P ) );
   f_pt_unsolved = leaf && ( f_P.unsolved > uns ) && ( ! f_P.accepted );
   const bool exact = ( d >= f_nD ) && ( ! f_prox );
   f_tail_cut = ( f_P.lbu >= cut( f_P ) ) ||
		( leaf && f_P.accepted && exact );
   f_tail_empty = ( f_sk == 1 ) ? ( f_r - 1 < f_lo ) : ( f_r + 1 > f_hi );
   if( ( ! leaf ) && ( ! f_empty ) )
    setup_children( f_P , d + 1 );
   bound = ( f_tail_empty || ( lfa && f_tail_cut ) )
	   ? lbc : std::min( lbc , f_P.lbu );
   if( f_empty )
    bound = Inf< double >();
   }
  }

 f_pending.reset();

 if( f_empty ) {
  f_has_sol = false;
  f_LB = Inf< double >();
  f_UB = Inf< double >();
  return( f_status = kInfeasible );
  }

 // the leaf of this node, if better than the cutoff, solved again
 if( f_has_sol ) {
  post_solve( f_P );
  f_UB = f_P.UB;
  f_x.assign( f_n , 0 );
  for( int k = 0 ; k < f_n ; ++k )
   f_x[ f_perm[ k ] ] = f_P.xbest[ k ];
  bound = std::min( bound , f_UB );
  }
 else
  f_UB = Inf< double >();
 f_LB = bound;

 if( f_timed_out && ( stop == kOK ) )
  stop = kStopTime;

 if( f_log && ( log_verbosity > 1 ) )
  *f_log << "FASTQPARelaxationSolver: depth " << d
	 << ( f_kind == 1 ? ", free" : ( f_sk == 1 ? ", below" : ", above" ) )
	 << ", status " << stop << ", bound " << f_LB << ", FAST-QPA "
	 << "iterations " << f_qp_it << std::endl;

 return( f_status = stop );

 }  // end( FASTQPARelaxationSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

std::shared_ptr< const FQDepthData > FASTQPARelaxationSolver::depth_data(
								       void )
{
 const auto cells = depth_collection();
 if( ! cells )
  return( FASTQPAMILPSolver::depth_data() );

 const auto key = depth_key();
 std::shared_ptr< const FQDepthData > dd;
 if( cells->read( key , dd ) && dd && depth_data_fits( *dd ) )
  return( dd );

 dd = FASTQPAMILPSolver::depth_data();
 if( ! dd )
  return( dd );

 // the data of another solver that has inserted them meanwhile are taken,
 // equal to these; data of another problem under the same key are replaced
 if( ! cells->write_with( key ,
			  [ & ]( std::shared_ptr< const FQDepthData > & v ) {
			   if( v && depth_data_fits( *v ) )
			    dd = v;
			   else
			    v = dd;
			   } ) )
  cells->write( key , dd );
 return( dd );

 }  // end( FASTQPARelaxationSolver::depth_data )

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

bool FASTQPARelaxationSolver::sync_order( void )
{
 if( ! f_Block )
  return( false );

 if( f_dirty ) {  // as prepare_search() does
  convert();
  f_reg = regularize();
  f_dirty = false;
  f_prep = false;
  f_order_ok = false;
  f_valid = -1;
  }

 if( ! f_order_ok ) {
  v_iperm.assign( f_n , -1 );
  for( int k = 0 ; k < f_n ; ++k )
   v_iperm[ f_perm[ k ] ] = k;
  f_order_ok = true;
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/

int FASTQPARelaxationSolver::internal_of( const ColVariable * var ) const
{
 const int col = index_of_variable( var );
 if( ( col < 0 ) || ( col >= int( v_iperm.size() ) ) )
  throw( std::invalid_argument( "FASTQPARelaxationSolver: a variable of a "
				"Change is not in the problem" ) );
 return( v_iperm[ col ] );
 }

/*--------------------------------------------------------------------------*/

std::string FASTQPARelaxationSolver::column_of( const ColVariable * var )
 const
{
 const int col = index_of_variable( var );
 if( ( col < 0 ) || ( col == Inf< int >() ) )
  return( "(not in the problem)" );
 return( "of column " + std::to_string( col ) );
 }

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::check_order( const ColVariable * var , int k ,
					   const char * what )
{
 if( ! sync_order() )
  return;  // checked by compute()
 const int i = internal_of( var );
 if( i != k )
  throw( std::invalid_argument(
	  std::string( "FASTQPARelaxationSolver::apply: the variable " ) +
	  column_of( var ) + " is " + what + " out of the order of the " +
	  "integer variables, as the " + std::to_string( i ) +
	  "-th of them in place of the " + std::to_string( k ) + "-th" ) );
 }

/*--------------------------------------------------------------------------*/

void FASTQPARelaxationSolver::materialize( void )
{
 const int d = int( v_fix.size() );
 if( d > f_n1 )
  throw( std::invalid_argument( "FASTQPARelaxationSolver::compute: more "
				"variables fixed than integer ones" ) );

 // the contract on the order, which apply() may not have been able to check
 for( int i = 0 ; i < d ; ++i )
  if( internal_of( v_fix[ i ].first ) != i )
   throw( std::invalid_argument( "FASTQPARelaxationSolver::compute: the "
				 "variable " + column_of( v_fix[ i ].first ) +
				 " is fixed out of the order of the integer "
				 "variables" ) );
 for( const auto & [ var , s ] : m_side )
  if( ( s.kind != 0 ) && ( internal_of( var ) > d ) )
   throw( std::invalid_argument( "FASTQPARelaxationSolver::compute: the "
				 "variable " + column_of( var ) +
				 " is bounded out of the order of the integer "
				 "variables" ) );

 if( f_valid < 0 ) {
  init_path( f_P );
  set_root( f_P );
  f_valid = 0;
  }

 // the entries are recomputed from the first fixing that differs
 int l = 0;
 while( ( l < std::min( f_valid , d ) ) &&
	( f_P.fix[ l ] == v_fix[ l ].second ) )
  ++l;
 f_valid = l;
 for( ; l < d ; ++l ) {
  make_child( f_P , l , v_fix[ l ].second );
  f_valid = l + 1;
  }

 // the multipliers of the father, if given [see put_State()]
 if( f_pending && ( f_pending->depth <= d ) ) {
  const int S = int( f_pending->lam.size() );
  for( int h = 0 ; h < S ; ++h ) {
   const int l2 = f_pending->depth + h;
   if( ( l2 > d ) || ( f_pending->lam[ h ].size() != std::size_t( f_m ) ) ||
       ( f_pending->act[ h ].size() != std::size_t( f_m ) ) )
    break;
   f_P.lam[ l2 ] = f_pending->lam[ h ];
   f_P.act[ l2 ] = f_pending->act[ h ];
   }
  }
 f_pending.reset();

 }  // end( FASTQPARelaxationSolver::materialize )

/*--------------------------------------------------------------------------*/

bool FASTQPARelaxationSolver::local_fixing_allowed( void )
{
 if( ( ! f_lfa_cell ) && f_global_information ) {
  auto cells = f_global_information->get_from_Universe<
		std::atomic< bool > >( GlobalInformation::str_AtomicFlags );
  if( cells && cells->contains( GlobalInformation::str_LocalFixingAllowed ) ) {
   f_lfa_cell = &( ( *cells )[ GlobalInformation::str_LocalFixingAllowed ] );
   f_lfa_cells = std::move( cells );
   }
  }

 return( f_lfa_cell ? f_lfa_cell->load() : true );
 }

/*--------------------------------------------------------------------------*/

std::shared_ptr< Collection< std::shared_ptr< const FQDepthData > > >
FASTQPARelaxationSolver::depth_collection( void )
{
 using DDColl = std::shared_ptr< const FQDepthData >;
 if( ( ! f_dd_cells ) && f_global_information ) {
  f_dd_cells = f_global_information->get_from_Universe< DDColl >(
							     str_FQDepthData );
  if( ! f_dd_cells ) {
   try {
    f_global_information->add_to_Universe< DDColl >( str_FQDepthData );
    }
   catch( const std::runtime_error & ) {}  // added by another one meanwhile
   f_dd_cells = f_global_information->get_from_Universe< DDColl >(
							     str_FQDepthData );
   }
  }
 return( f_dd_cells );
 }

/*--------------------------------------------------------------------------*/

std::string FASTQPARelaxationSolver::depth_key( void ) const
{
 // FNV-1a of what the data depend on [see FQDepthData::same_source()]
 std::uint64_t h = 14695981039346656037ULL;
 const auto mix = [ & ]( const void * p , std::size_t len ) {
  const auto b = static_cast< const unsigned char * >( p );
  for( std::size_t i = 0 ; i < len ; ++i ) {
   h ^= b[ i ];
   h *= 1099511628211ULL;
   }
  };
 const int sz[] = { f_n , f_n1 , f_m , f_nD , f_prox ? 1 : 0 };
 mix( sz , sizeof( sz ) );
 const double pr[] = { f_eps_factor , f_pd_tol };
 mix( pr , sizeof( pr ) );
 mix( f_perm.data() , f_perm.size() * sizeof( int ) );
 mix( f_Qs.data() , f_Qs.size() * sizeof( double ) );
 mix( f_A.data() , f_A.size() * sizeof( double ) );

 char buf[ 17 ];
 std::snprintf( buf , sizeof( buf ) , "%016llx" ,
		static_cast< unsigned long long >( h ) );
 return( buf );
 }

/*--------------------------------------------------------------------------*/
/*----------------- End File FASTQPARelaxationSolver.cpp -------------------*/
/*--------------------------------------------------------------------------*/
