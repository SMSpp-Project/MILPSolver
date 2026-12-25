/*--------------------------------------------------------------------------*/
/*---------------------- File MILPRelaxationSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the MILPRelaxationSolver class.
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
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <unordered_set>

#include "ConeConstraint.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "MILPRelaxationSolver.h"

#include "OneVarConstraint.h"

#include "QuadFunction.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// whether \p status leaves a solution of the relaxation to read
bool solved( int status )
{
 return( ( status >= Solver::kOK ) && ( status < Solver::kError ) &&
	 ( status != Solver::kInfeasible ) && ( status != Solver::kUnbounded ) &&
	 ( status != Solver::kCutOff ) );
 }

/// runs an action when it goes out of scope, exceptions included
class ScopeExit
{
 public:
 explicit ScopeExit( std::function< void( void ) > action )
  : f_action( std::move( action ) ) {}
 ScopeExit( const ScopeExit & ) = delete;
 ScopeExit & operator=( const ScopeExit & ) = delete;
 ~ScopeExit() { f_action(); }

 private:
 std::function< void( void ) > f_action;
 };

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------------- FACTORIES -------------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( MILPRelaxationChange );

/*--------------------------------------------------------------------------*/
/*------------------------ METHODS OF MILPSolver ---------------------------*/
/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::set_Block( Block * block )
{
 if( f_Block != block ) {
  f_rule.reset();
  f_status = kError;
  f_read = true;
  f_x.clear();
  f_integral = false;
  f_rounded = false;
  f_round_x.clear();
  f_pending.reset();
  f_estimates.clear();
  f_unfix.clear();
  }
 MILPSolver::set_Block( block );
 }

/*--------------------------------------------------------------------------*/

int MILPRelaxationSolver::compute( bool changedvars )
{
 f_estimates.clear();
 f_status = MILPSolver::compute( changedvars );
 f_read = false;
 if( ! f_Block )
  return( f_status );
 // the sense of the problem just solved, as MILPSolver::compute() has read
 // it from the Block under its lock, which is given back by now
 f_max = ( objsense == -1 );

 // the bound of a child just after its father branched is an observation
 // of the pseudocost of the variable branched upon [see intBranchEstimate]
 if( f_pending ) {
  const auto b = *f_pending;
  f_pending.reset();
  if( ( f_status >= kOK ) && ( f_status < kError ) &&
      ( f_status != kInfeasible ) ) {
   const double bound = node_bound();
   if( std::isfinite( bound ) )
    f_rule.observe( b.col , b.dir , b.moved , b.node , bound , f_max );
   }
  }

 return( f_status );

 }  // end( MILPRelaxationSolver::compute )

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR HANDLING PARAMETERS ---------------------*/
/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intBranchStrategy ):
   if( ( value != eMostFractional ) && ( value != eStrongBranching ) &&
       ( value != eLearned ) )
    throw( std::invalid_argument( "MILPRelaxationSolver::set_par: "
				  "invalid intBranchStrategy " +
				  std::to_string( value ) ) );
   f_rule.set_strategy( value );
   break;
  case( intStrongCands ):    f_rule.set_strong_cands( value ); break;
  case( intBranchEstimate ): f_rule.set_estimate( value ); break;
  case( intRoundRelaxation ): f_round = ( value != 0 ); break;
  default:                   MILPSolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::set_par( idx_type par , std::string && value )
{
 switch( par ) {
  case( strStrongLog ):     f_rule.set_strong_log( std::move( value ) ); break;
  case( strBranchModel ):   f_rule.set_branch_model( std::move( value ) );
                            break;
  case( strEstimateModel ): f_rule.set_estimate_model( std::move( value ) );
                            break;
  default:                  MILPSolver::set_par( par , std::move( value ) );
  }
 }

/*--------------------------------------------------------------------------*/

int MILPRelaxationSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intBranchStrategy ): return( eMostFractional );
  case( intStrongCands ):    return( 10 );
  case( intBranchEstimate ): return( 0 );
  case( intRoundRelaxation ): return( 1 );
  default:                   return( MILPSolver::get_dflt_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

int MILPRelaxationSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intBranchStrategy ): return( f_rule.get_strategy() );
  case( intStrongCands ):    return( f_rule.get_strong_cands() );
  case( intBranchEstimate ): return( f_rule.get_estimate() );
  case( intRoundRelaxation ): return( f_round );
  default:                   return( MILPSolver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::get_dflt_str_par( idx_type par )
 const
{
 static const std::string empty;
 if( ( par >= strStrongLog ) && ( par < strLastAlgParMRS ) )
  return( empty );
 return( MILPSolver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::get_str_par( idx_type par ) const
{
 switch( par ) {
  case( strStrongLog ):     return( f_rule.get_strong_log() );
  case( strBranchModel ):   return( f_rule.get_branch_model() );
  case( strEstimateModel ): return( f_rule.get_estimate_model() );
  default:                  return( MILPSolver::get_str_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPRelaxationSolver::int_par_str2idx(
					     const std::string & name ) const
{
 if( name == "intBranchStrategy" ) return( intBranchStrategy );
 if( name == "intStrongCands" )    return( intStrongCands );
 if( name == "intBranchEstimate" ) return( intBranchEstimate );
 if( name == "intRoundRelaxation" ) return( intRoundRelaxation );
 return( MILPSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::int_par_idx2str( idx_type par )
 const
{
 static const std::array< std::string , 4 > names = {
  "intBranchStrategy" , "intStrongCands" , "intBranchEstimate" ,
  "intRoundRelaxation" };
 if( ( par >= intBranchStrategy ) && ( par < intLastAlgParMRS ) )
  return( names[ par - intBranchStrategy ] );
 return( MILPSolver::int_par_idx2str( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPRelaxationSolver::str_par_str2idx(
					     const std::string & name ) const
{
 if( name == "strStrongLog" )     return( strStrongLog );
 if( name == "strBranchModel" )   return( strBranchModel );
 if( name == "strEstimateModel" ) return( strEstimateModel );
 return( MILPSolver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::str_par_idx2str( idx_type par )
 const
{
 static const std::array< std::string , 3 > names = {
  "strStrongLog" , "strBranchModel" , "strEstimateModel" };
 if( ( par >= strStrongLog ) && ( par < strLastAlgParMRS ) )
  return( names[ par - strStrongLog ] );
 return( MILPSolver::str_par_idx2str( par ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS OF RelaxationSolver ------------------------*/
/*--------------------------------------------------------------------------*/

Change * MILPRelaxationSolver::apply( Change * chg , bool doUndo )
{
 if( ! f_Block )
  throw( std::logic_error( "MILPRelaxationSolver::apply: no Block" ) );

 // the next compute() solves the child of this branching, if any, as the
 // Changes of the path to a node are applied from the root down; an undo
 // Change is a plain AbstractChange, which records none
 f_pending.reset();
 if( f_rule.get_estimate() )
  if( auto mc = dynamic_cast< MILPRelaxationChange * >( chg ) )
   f_pending = mc->get_branching();

 return( apply_change( chg , doUndo ) );
 }

/*--------------------------------------------------------------------------*/

Change * MILPRelaxationSolver::apply_change( Change * chg , bool doUndo )
{
 Change * undo = nullptr;
 if( apply_in_solver( chg , doUndo , undo ) )
  return( undo );
 return( chg->apply( f_Block , doUndo ) );
 }

/*--------------------------------------------------------------------------*/

bool MILPRelaxationSolver::apply_in_solver( Change * chg , bool doUndo ,
					    Change * & undo )
{
 const auto ac = dynamic_cast< const AbstractChange * >( chg );
 if( ( ! ac ) || ac->get_paths().empty() || ( ! can_write_col_bounds() ) )
  return( false );
 const int type = ac->get_type();
 const bool side = ( type == AbstractChange::eChgLB ) ||
                   ( type == AbstractChange::eChgUB );
 if( ( ! side ) && ( type != AbstractChange::eFixX ) &&
     ( type != AbstractChange::eUnfixX ) )
  return( false );
 if( ( type != AbstractChange::eUnfixX ) && ac->get_data().empty() )
  return( false );

 // the variable, its bounds and its Constraint are read from the Block
 // under its read lock, given back before the Change is left to the Block:
 // AbstractChange::apply() takes no lock of its own, and writes the Block
 // under the one that the caller of apply() holds, if any
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  return( false );

 // a variable fixed in the Block is left to the Block
 const AbstractPath & path = ac->get_paths()[ 0 ];
 const auto var = path.get_element< ColVariable >( f_Block );
 if( ( ! var ) || var->is_fixed() )
  return( false );
 const int j = index_of_variable( var );
 if( ( j < 0 ) || ( j >= numcols ) )
  return( false );

 const auto it = f_col_bounds.find( var );
 const bool had = ( it != f_col_bounds.end() );
 const std::array< double , 2 > old = had ? it->second :
  std::array< double , 2 >{ - Inf< double >() , Inf< double >() };
 const auto blk = block_bounds( *var );
 auto bd = old;
 int utype = type;
 std::vector< double > udata;

 // the undo is the AbstractChange that AbstractChange::apply() gives: the
 // side of the Block, unless the solver has a tighter one
 if( side ) {
  const int s = ( type == AbstractChange::eChgUB );
  const bool tighter = had && ( s ? ( old[ 1 ] < blk[ 1 ] )
			            : ( old[ 0 ] > blk[ 0 ] ) );
  udata = { tighter ? old[ s ] : change_side( *var , s ) };
  bd[ s ] = ac->get_data()[ 0 ];
  }
 else
  if( type == AbstractChange::eFixX ) {
   if( f_unfix.contains( var ) )
    return( false );
   bd[ 0 ] = bd[ 1 ] = ac->get_data()[ 0 ];
   utype = AbstractChange::eUnfixX;
   }
  else {
   const auto fit = f_unfix.find( var );
   if( fit == f_unfix.end() )
    return( false );
   udata = { old[ 0 ] };
   utype = AbstractChange::eFixX;
   bd = fit->second ? *( fit->second ) : std::array< double , 2 >{
                                       - Inf< double >() , Inf< double >() };
   }

 // the bounds of the solver are kept only where tighter than the Block's
 if( ( bd[ 0 ] > blk[ 0 ] ) || ( bd[ 1 ] < blk[ 1 ] ) )
  f_col_bounds[ var ] = bd;
 else
  f_col_bounds.erase( var );
 if( ! write_col_bounds( *var ) ) {
  if( had )
   f_col_bounds[ var ] = old;
  else
   f_col_bounds.erase( var );
  return( false );
  }

 if( type == AbstractChange::eFixX )
  f_unfix[ var ] = had ? std::optional< std::array< double , 2 > >( old )
                       : std::nullopt;
 else
  if( type == AbstractChange::eUnfixX )
   f_unfix.erase( var );

 if( doUndo )
  undo = new AbstractChange( utype , std::move( udata ) , { path } );
 return( true );

 }  // end( MILPRelaxationSolver::apply_in_solver )

/*--------------------------------------------------------------------------*/

double MILPRelaxationSolver::change_side( const ColVariable & var , bool ub )
{
 for( Block::Index i = 0 ; i < var.get_num_active() ; ++i ) {
  auto dep = var.get_active( i );
  if( auto c = dynamic_cast< const BoxConstraint * >( dep ) )
   return( ub ? c->get_rhs() : c->get_lhs() );
  if( ! ub )
   if( auto c = dynamic_cast< const LBConstraint * >( dep ) )
    return( c->get_lhs() );
  if( ub )
   if( auto c = dynamic_cast< const UBConstraint * >( dep ) )
    return( c->get_rhs() );
  }
 return( ub ? Inf< double >() : - Inf< double >() );
 }

/*--------------------------------------------------------------------------*/

std::vector< Change * > MILPRelaxationSolver::branch( void )
{
 f_estimates.clear();
 read_solution();
 if( f_x.empty() || f_integral )
  return( std::vector< Change * >() );

 auto cands = candidates();
 if( cands.empty() )
  return( std::vector< Change * >() );
 f_rule.count_call();

 // the bound of the node, before strong branching solves its children
 const double node = node_bound();
 const BranchingRule::Fixed fixed = [ this ] { return( fixed_fraction() ); };

 std::size_t pos = 0;
 if( f_rule.get_strategy() == eStrongBranching ) {
  // each child starts from the State of the node, which the back-end has
  // again afterwards [see get_State()]
  std::shared_ptr< const State > state( get_State() );
  ScopeExit restore( [ & ] {
   if( state )
    put_State( *state );
   } );
  pos = f_rule.choose( cands , node , f_max , fixed ,
		       evaluator( cands , state ) );
  }
 else
  pos = f_rule.choose( cands , node , f_max , fixed , nullptr );

 const auto & bc = cands[ pos ];
 auto ch = children( bc , node );
 const bool up_first = ( std::ceil( bc.value ) - bc.value ) <
                       ( bc.value - std::floor( bc.value ) );

 if( f_rule.get_estimate() ) {
  auto est = f_rule.estimates( cands , bc.id , node , f_max , fixed );
  if( up_first && ( est.size() == 2 ) )
   std::swap( est[ 0 ] , est[ 1 ] );
  f_estimates = std::move( est );
  }

 if( up_first )
  return( std::vector< Change * >{ ch[ 1 ] , ch[ 0 ] } );
 return( std::vector< Change * >{ ch[ 0 ] , ch[ 1 ] } );

 }  // end( MILPRelaxationSolver::branch )

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::get_true_var_solution( Configuration * solc )
{
 read_solution();
 if( ( ! f_integral ) && f_rounded ) {
  write_var_solution( f_round_x , solc );
  return;
  }
 if( ! f_integral )
  return;
 auto x = f_x;
 for( auto col : v_int_col )
  x[ col ] = std::round( x[ col ] );
 write_var_solution( x , solc );
 }

/*--------------------------------------------------------------------------*/

Solution * MILPRelaxationSolver::get_true_solution( Configuration * solc )
{
 read_solution();
 if( ! ( f_integral || f_rounded ) )
  return( nullptr );

 // the Block is given back also if writing the solution throws
 BlockLock lck( f_Block , f_id );
 if( ! lck )
  throw( std::runtime_error( "MILPRelaxationSolver::get_true_solution: "
			     "unable to lock the Block" ) );
 get_true_var_solution( solc );
 auto solution = f_Block->get_Solution( solc , false );
 lck.unlock();
 return( solution );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::read_solution( void )
{
 if( f_read )
  return;
 f_read = true;
 f_x.clear();
 f_integral = false;
 f_rounded = false;
 f_round_x.clear();
 f_value = 0;
 if( ! solved( f_status ) )
  return;

 try {
  get_col_solution( f_x );
  }
 catch( const std::exception & ) {
  f_x.clear();
  }
 if( f_x.empty() )
  return;
 f_value = get_var_value();

 // the integrality of the variables, and for the rounding their bounds,
 // the Objective and the rows, are read from the Block under its read lock,
 // as MILPSolver::compute() has given back its own
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  throw( std::runtime_error( "MILPRelaxationSolver::read_solution: unable "
			     "to read_lock the Block" ) );

 v_int_col.clear();
 v_int_var.clear();
 const int n = std::min( get_numcols() , int( f_x.size() ) );
 for( int i = 0 ; i < n ; ++i ) {
  auto var = variable_with_index( i );
  if( var && var->is_integer() ) {
   v_int_col.push_back( i );
   v_int_var.push_back( var );
   }
  }

 const double tol = get_dbl_par( dblIntFeasTol );
 f_integral = ( f_status == kOK );
 bool fractional = false;
 for( auto col : v_int_col )
  if( std::abs( f_x[ col ] - std::round( f_x[ col ] ) ) > tol ) {
   f_integral = false;
   fractional = true;
   break;
   }

 if( fractional && f_round && ( f_status == kOK ) )
  round_solution();
 }

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::round_solution( void )
{
 // the rows that the Block separates are not all in the problem
 if( ( relax_int_vars == 2 ) || CutSepPar )
  return;

 // each integer variable that is not integer at the integer nearest to it
 // within its bounds, those that are integer being within them already
 auto x = f_x;
 std::vector< const ColVariable * > moved;
 std::array< bool , 2 > con;
 for( std::size_t k = 0 ; k < v_int_col.size() ; ++k ) {
  double & xj = x[ v_int_col[ k ] ];
  const double r = std::round( xj );
  if( r == xj )
   continue;
  if( ! std::isfinite( r ) )
   return;
  const auto bd = node_bounds( *v_int_var[ k ] , con );
  const double lo = std::ceil( bd[ 0 ] );
  const double up = std::floor( bd[ 1 ] );
  if( lo > up )
   return;
  if( const double c = std::clamp( r , lo , up ) ; c != xj ) {
   xj = c;
   moved.push_back( v_int_var[ k ] );
   }
  }

 // the value at the point of a LinearFunction or a DQuadFunction (a
 // QuadFunction included), with the constraints weights of the row c if
 // any, NaN for another Function or for a Variable that is not a column
 const double NaN = std::numeric_limits< double >::quiet_NaN();
 auto at = [ & ]( const Variable * v ) {
  const auto cv = memo_cast< const ColVariable * >( v );
  const int j = cv ? index_of_variable( cv ) : -1;
  return( ( j >= 0 ) && ( j < int( x.size() ) ) ? x[ j ] : NaN );
  };
 auto value = [ & ]( const Function * f , const Constraint * c ) {
  if( auto lf = memo_cast< const LinearFunction * >( f ) ) {
   double a = lf->get_constant_term();
   for( const auto & [ var , coeff ] : lf->get_v_var() )
    a += ( c && f_cons_weighted ? coeff * constraints_weight( var , c )
                                : coeff ) * at( var );
   return( a );
   }
  auto df = memo_cast< const DQuadFunction * >( f );
  if( ! df )
   return( NaN );
  double a = df->get_constant_term();
  for( const auto & el : df->get_v_var() ) {
   const double xj = at( std::get< 0 >( el ) );
   a += ( std::get< 1 >( el ) + std::get< 2 >( el ) * xj ) * xj;
   }
  if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
   QuadFunction::v_off_diag_term nd;
   qf->get_v_nd_var( nd );
   for( const auto & [ r , s , q ] : nd )
    a += q * at( qf->get_active_var( r ) ) * at( qf->get_active_var( s ) );
   }
  return( a );
  };

 // the value, first, since one not better than the cutoff is of no use
 double fv = 0;
 for( auto qb : v_BFS ) {
  if( is_objective_excluded( qb ) )
   continue;
  auto obj = memo_cast< const FRealObjective * >( qb->get_objective() );
  if( ( ! obj ) || ( ! obj->get_function() ) )
   continue;
  const auto it = f_obj_weight.find( qb );
  fv += ( it == f_obj_weight.end() ? 1 : it->second ) *
        value( obj->get_function() , nullptr );
  }
 if( ! std::isfinite( fv ) )
  return;
 if( f_max ? fv <= get_dbl_par( dblLwCutOff )
           : fv >= get_dbl_par( dblUpCutOff ) )
  return;

 // a value better than the bound of the node, which the tolerances of the
 // rows and of the integrality allow, is not taken: a driver may read it as
 // a contradictory certificate
 if( const double bound = node_bound() ; f_max ? fv > bound : fv < bound )
  return;

 // the rows of the problem with a variable that has moved, up to an
 // absolute tolerance, as that of the back-end
 const double eps = get_dbl_par( dblFAccSol );
 std::unordered_set< const FRowConstraint * > seen;
 for( auto var : moved )
  for( Block::Index i = 0 ; i < var->get_num_active() ; ++i ) {
   auto dep = var->get_active( i );
   if( auto row = memo_cast< const FRowConstraint * >( dep ) ) {
    if( row->is_relaxed() || ( index_of_constraint( row ) >= Inf< int >() )
	|| ( ! seen.insert( row ).second ) )
     continue;
    const double a = value( row->get_function() , row );
    if( std::isnan( a ) )
     return;
    const double l = row->get_lhs();
    const double u = row->get_rhs();
    if( ( l - a > eps ) || ( a - u > eps ) )
     return;
    }
   else
    if( auto cone = memo_cast< const ConeConstraint * >( dep ) )
     if( ( ! cone->is_relaxed() ) && is_mine( cone->get_Block() ) )
      return;
   }

 f_round_x = std::move( x );
 f_round_value = fv;
 f_rounded = true;

 }  // end( MILPRelaxationSolver::round_solution )

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPRelaxationSolver::node_bounds(
		    const ColVariable & var , std::array< bool , 2 > & con ) const
{
 std::array< double , 2 > bd = { var.get_lb() , var.get_ub() };
 con = { false , false };
 for( Block::Index i = 0 ; i < var.get_num_active() ; ++i ) {
  auto dep = var.get_active( i );
  if( auto c = memo_cast< const BoxConstraint * >( dep ) ) {
   bd[ 0 ] = std::max( bd[ 0 ] , double( c->get_lhs() ) );
   bd[ 1 ] = std::min( bd[ 1 ] , double( c->get_rhs() ) );
   con = { true , true };
   }
  else
   if( auto c = memo_cast< const LBConstraint * >( dep ) ) {
    bd[ 0 ] = std::max( bd[ 0 ] , double( c->get_lhs() ) );
    con[ 0 ] = true;
    }
   else
    if( auto c = memo_cast< const UBConstraint * >( dep ) ) {
     bd[ 1 ] = std::min( bd[ 1 ] , double( c->get_rhs() ) );
     con[ 1 ] = true;
     }
  }
 if( const auto it = f_col_bounds.find( & var ) ; it != f_col_bounds.end() ) {
  bd[ 0 ] = std::max( bd[ 0 ] , it->second[ 0 ] );
  bd[ 1 ] = std::min( bd[ 1 ] , it->second[ 1 ] );
  }
 if( var.is_fixed() )
  bd[ 0 ] = bd[ 1 ] = var.get_value();
 return( bd );
 }

/*--------------------------------------------------------------------------*/

double MILPRelaxationSolver::fixed_fraction( void ) const
{
 if( v_int_var.empty() )
  return( 0 );
 BlockLock lck( f_Block , f_id , true );  // the bounds are in the Block
 if( ! lck )
  throw( std::runtime_error( "MILPRelaxationSolver::fixed_fraction: "
			     "unable to read_lock the Block" ) );
 std::size_t k = 0;
 std::array< bool , 2 > con;
 for( auto var : v_int_var ) {
  const auto bd = node_bounds( *var , con );
  if( bd[ 0 ] >= bd[ 1 ] )
   ++k;
  }
 return( double( k ) / v_int_var.size() );
 }

/*--------------------------------------------------------------------------*/

std::vector< BranchCandidate > MILPRelaxationSolver::candidates( void ) const
{
 const double tol = get_dbl_par( dblIntFeasTol );
 const auto n = v_int_col.size();
 std::vector< BranchCandidate > cands;
 for( std::size_t k = 0 ; k < n ; ++k ) {
  const double x = f_x[ v_int_col[ k ] ];
  if( std::abs( x - std::round( x ) ) <= tol )
   continue;
  cands.push_back( { std::size_t( v_int_col[ k ] ) , x , x , 0 ,
		     n > 1 ? double( k ) / ( n - 1 ) : 0 , 0 } );
  }
 BranchingFeatures::sort_by_fractionality( cands );
 return( cands );
 }

/*--------------------------------------------------------------------------*/

std::array< Change * , 2 > MILPRelaxationSolver::children(
				   const BranchCandidate & bc , double node )
{
 static const std::string _prfx = "MILPRelaxationSolver::children: ";

 const auto it = std::lower_bound( v_int_col.begin() , v_int_col.end() ,
				   int( bc.id ) );
 if( ( it == v_int_col.end() ) || ( *it != int( bc.id ) ) )
  throw( std::logic_error( _prfx + "column " + std::to_string( bc.id ) +
			   " is not an integer one" ) );
 const auto & var = *v_int_var[ it - v_int_col.begin() ];

 // the bounds of the variable, its Constraint and its path are read from
 // the Block under its read lock
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  throw( std::runtime_error( _prfx + "unable to read_lock the Block" ) );

 std::array< bool , 2 > con;
 const auto bd = node_bounds( var , con );
 const double dn = std::floor( bc.value );
 const double up = std::ceil( bc.value );

 // a side with no Constraint is changed by fixing the variable if its
 // type allows it, i.e., the other side of the type is the integer next
 // to the value, or else in the solver only [see apply_in_solver()]
 auto child = [ & ]( int dir ) -> Change * {
  const double value = dir ? up : dn;
  const MILPRelaxationChange::Branching b = {
   bc.id , dir , dir ? up - bc.value : bc.value - dn , node };
  int type;
  if( con[ dir ? 0 : 1 ] )
   type = dir ? AbstractChange::eChgLB : AbstractChange::eChgUB;
  else
   if( value == bd[ dir ? 1 : 0 ] )
    type = AbstractChange::eFixX;
   else
    if( can_write_col_bounds() )
     type = dir ? AbstractChange::eChgLB : AbstractChange::eChgUB;
    else
     throw( std::invalid_argument( _prfx + "the variable of column " +
				   std::to_string( bc.id ) + " has no " +
				   ( dir ? "LB" : "UB" ) + " to change" ) );
  return( new MILPRelaxationChange( type , { value } ,
				    { AbstractPath( &var , f_Block ) } ,
				    b ) );
  };

 std::array< Change * , 2 > ch = { child( 0 ) , nullptr };
 try {
  ch[ 1 ] = child( 1 );
  }
 catch( ... ) {
  delete ch[ 0 ];
  throw;
  }
 return( ch );

 }  // end( MILPRelaxationSolver::children )

/*--------------------------------------------------------------------------*/

BranchingRule::Evaluator MILPRelaxationSolver::evaluator(
				const std::vector< BranchCandidate > & cands ,
				const std::shared_ptr< const State > & state )
{
 // a child is solved by the compute() of MILPSolver, which leaves alone
 // what the last compute() has found [see compute()], from the State of
 // the node, which carries the bounds of the node in the solver only, hence
 // given before the Change of the child
 return( [ this , & cands , state ]( std::size_t i ) {
  std::array< double , 2 > bounds;
  const auto ch = children( cands[ i ] , 0 );
  std::array< std::unique_ptr< Change > , 2 > own = {
   std::unique_ptr< Change >( ch[ 0 ] ) ,
   std::unique_ptr< Change >( ch[ 1 ] ) };
  for( int dir = 0 ; dir < 2 ; ++dir ) {
   if( state )
    put_State( *state );
   std::unique_ptr< Change > undo( apply_change( own[ dir ].get() , true ) );
   ScopeExit back( [ & ] {
    if( undo )
     apply_change( undo.get() , false );
    } );
   const int status = MILPSolver::compute( false );
   if( ( status == kInfeasible ) || ( status == kCutOff ) )
    bounds[ dir ] = f_max ? - Inf< double >() : Inf< double >();
   else
    if( ( status >= kOK ) && ( status < kError ) )
     bounds[ dir ] = node_bound();
    else  // not evaluated [see BranchingRule::Evaluator]
     bounds[ dir ] = std::numeric_limits< double >::quiet_NaN();
   }
  return( bounds );
  } );

 }  // end( MILPRelaxationSolver::evaluator )

/*--------------------------------------------------------------------------*/
/*------------------- End File MILPRelaxationSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
