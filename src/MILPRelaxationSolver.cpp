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
  f_pumped = false;
  f_round_x.clear();
  f_pending.reset();
  f_estimates.clear();
  f_unfix.clear();
  f_depth = 0;
  f_pump_rng.seed( std::mt19937::default_seed );
  }
 MILPSolver::set_Block( block );
 }

/*--------------------------------------------------------------------------*/

int MILPRelaxationSolver::compute( bool changedvars )
{
 // the mutex is given back however compute() is left, an exception
 // included; MILPSolver::compute() takes it again
 std::lock_guard< Solver > guard( *this );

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

 // the feasibility pump, if the rounding is not a true solution [see
 // intRoundRelaxation and intPumpFreq]
 if( ( f_status == kOK ) && pump_here() ) {
  read_solution();
  if( ( ! f_x.empty() ) && ( ! f_integral ) && ( ! f_rounded ) )
   pump();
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
  case( intRoundRelaxation ):
   if( ( value < 0 ) || ( value > 2 ) )
    throw( std::invalid_argument( "MILPRelaxationSolver::set_par: "
				  "invalid intRoundRelaxation " +
				  std::to_string( value ) ) );
   f_round = value;
   break;
  case( intPumpIter ):
  case( intPumpFreq ):
  case( intPumpPerturb ):
   if( value < 0 )
    throw( std::invalid_argument( "MILPRelaxationSolver::set_par: "
				  "negative " + int_par_idx2str( par ) ) );
   ( par == intPumpIter ? f_pump_iter : par == intPumpFreq ? f_pump_freq
                                                         : f_pump_perturb )
    = value;
   break;
  default:                   MILPSolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblPumpAlpha ):
  case( dblPumpAlphaDecay ):
   if( ! ( ( value >= 0 ) && ( value <= 1 ) ) )
    throw( std::invalid_argument( "MILPRelaxationSolver::set_par: " +
				  dbl_par_idx2str( par ) + " " +
				  std::to_string( value ) +
				  " not in [ 0 , 1 ]" ) );
   ( par == dblPumpAlpha ? f_pump_alpha : f_pump_decay ) = value;
   break;
  default: MILPSolver::set_par( par , value );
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
  case( intPumpIter ):       return( 50 );
  case( intPumpFreq ):       return( 0 );
  case( intPumpPerturb ):    return( 10 );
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
  case( intPumpIter ):       return( f_pump_iter );
  case( intPumpFreq ):       return( f_pump_freq );
  case( intPumpPerturb ):    return( f_pump_perturb );
  default:                   return( MILPSolver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double MILPRelaxationSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblPumpAlpha ):      return( 1 );
  case( dblPumpAlphaDecay ): return( 0.9 );
  default:                   return( MILPSolver::get_dflt_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double MILPRelaxationSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblPumpAlpha ):      return( f_pump_alpha );
  case( dblPumpAlphaDecay ): return( f_pump_decay );
  default:                   return( MILPSolver::get_dbl_par( par ) );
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
 if( name == "intPumpIter" )       return( intPumpIter );
 if( name == "intPumpFreq" )       return( intPumpFreq );
 if( name == "intPumpPerturb" )    return( intPumpPerturb );
 return( MILPSolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::int_par_idx2str( idx_type par )
 const
{
 static const std::array< std::string , 7 > names = {
  "intBranchStrategy" , "intStrongCands" , "intBranchEstimate" ,
  "intRoundRelaxation" , "intPumpIter" , "intPumpFreq" ,
  "intPumpPerturb" };
 if( ( par >= intBranchStrategy ) && ( par < intLastAlgParMRS ) )
  return( names[ par - intBranchStrategy ] );
 return( MILPSolver::int_par_idx2str( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPRelaxationSolver::dbl_par_str2idx(
					     const std::string & name ) const
{
 if( name == "dblPumpAlpha" )      return( dblPumpAlpha );
 if( name == "dblPumpAlphaDecay" ) return( dblPumpAlphaDecay );
 return( MILPSolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::dbl_par_idx2str( idx_type par )
 const
{
 static const std::array< std::string , 2 > names = {
  "dblPumpAlpha" , "dblPumpAlphaDecay" };
 if( ( par >= dblPumpAlpha ) && ( par < dblLastAlgParMRS ) )
  return( names[ par - dblPumpAlpha ] );
 return( MILPSolver::dbl_par_idx2str( par ) );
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
 // Change records none
 f_pending.reset();
 const auto mc = dynamic_cast< MILPRelaxationChange * >( chg );
 if( mc && f_rule.get_estimate() )
  f_pending = mc->get_branching();

 // the depth of the node the Change leads to, if any, and the undo leads
 // back to that of the node the Change is applied in
 const int from = f_depth;
 Change * undo = apply_change( chg , doUndo );
 if( ( ! mc ) || ( ! mc->get_depth() ) )
  return( undo );
 f_depth = *mc->get_depth();
 if( auto ac = dynamic_cast< AbstractChange * >( undo ) ) {
  auto back = new MILPRelaxationChange( ac->get_type() ,
		 std::vector< double >( ac->get_data() ) ,
		 std::vector< AbstractPath >( ac->get_paths() ) ,
		 std::nullopt , from );
  delete undo;
  undo = back;
  }
 return( undo );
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

OneVarConstraint * MILPRelaxationSolver::side_bound( const ColVariable & var ,
						 bool ub ) const
{
 for( auto * i : var.active_stuff() ) {
  auto box = cast_bound( i );
  if( ( ! box ) || box->is_relaxed() )
   continue;
  if( memo_cast< BoxConstraint * >( box ) ||
      ( ub ? bool( memo_cast< UBConstraint * >( box ) )
           : bool( memo_cast< LBConstraint * >( box ) ) ) )
   return( box );
  }
 return( nullptr );
 }

/*--------------------------------------------------------------------------*/

double MILPRelaxationSolver::change_side( const ColVariable & var ,
					  bool ub ) const
{
 const auto box = side_bound( var , ub );
 if( ! box )
  return( ub ? Inf< double >() : - Inf< double >() );
 return( ub ? box->get_rhs() : box->get_lhs() );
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
 f_pumped = false;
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

 if( fractional && f_round && ( f_status == kOK ) ) {
  std::vector< double > x;
  round_solution( f_x , node_bound() , x );
  }
 }

/*--------------------------------------------------------------------------*/

bool MILPRelaxationSolver::round_solution( const std::vector< double > & from ,
					   double bound ,
					   std::vector< double > & x )
{
 // the rows that the Block separates are not all in the problem
 x.clear();
 if( ( relax_int_vars == 2 ) || CutSepPar )
  return( false );

 // each integer variable that is not integer at the integer nearest to it
 // within its bounds, those that are integer being within them already
 x = from;
 std::vector< const ColVariable * > moved;
 std::array< bool , 2 > con;
 for( std::size_t k = 0 ; k < v_int_col.size() ; ++k ) {
  double & xj = x[ v_int_col[ k ] ];
  const double r = std::round( xj );
  if( r == xj )
   continue;
  const auto bd = node_bounds( *v_int_var[ k ] , con );
  const double lo = std::ceil( bd[ 0 ] );
  const double up = std::floor( bd[ 1 ] );
  if( ( ! std::isfinite( r ) ) || ( lo > up ) ) {
   x.clear();
   return( false );
   }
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
  return( false );
 if( f_max ? fv <= get_dbl_par( dblLwCutOff )
           : fv >= get_dbl_par( dblUpCutOff ) )
  return( false );

 // a value better than the bound of the node, which the tolerances of the
 // rows and of the integrality allow, is not taken: a driver may read it as
 // a contradictory certificate
 if( f_max ? fv > bound : fv < bound )
  return( false );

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
     return( false );
    const double l = row->get_lhs();
    const double u = row->get_rhs();
    if( ( l - a > eps ) || ( a - u > eps ) )
     return( false );
    }
   else
    if( auto cone = memo_cast< const ConeConstraint * >( dep ) )
     if( ( ! cone->is_relaxed() ) && is_mine( cone->get_Block() ) )
      return( false );
   }

 f_round_x = x;
 f_round_value = fv;
 f_rounded = true;
 return( true );

 }  // end( MILPRelaxationSolver::round_solution )

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::pump( void )
{
 static const std::string _prfx = "MILPRelaxationSolver::pump: ";

 if( ! can_write_obj_coefs() ) {
  pump_warn( "the back-end cannot write the costs in the solver only" );
  return;
  }
 if( ( relax_int_vars == 2 ) || CutSepPar )
  return;

 // what the pump needs of the Block, read under its read lock: the costs
 // of the Objective, the bounds of the integer variables in the node and
 // the rounding of the solution of the relaxation; the bound of the node is
 // that of the relaxation, before the pump solves anything
 const double bound = node_bound();
 const auto nint = v_int_col.size();
 std::vector< double > c;
 std::vector< double > lo( nint ) , up( nint );
 std::vector< double > xt;
 {
  BlockLock lck( f_Block , f_id , true );
  if( ! lck )
   throw( std::runtime_error( _prfx + "unable to read_lock the Block" ) );
  if( ! objective_costs( c ) ) {
   pump_warn( "the Objective is not linear" );
   return;
   }
  std::array< bool , 2 > con;
  for( std::size_t k = 0 ; k < nint ; ++k ) {
   const auto bd = node_bounds( *v_int_var[ k ] , con );
   lo[ k ] = std::ceil( bd[ 0 ] );
   up[ k ] = std::floor( bd[ 1 ] );
   }
  if( round_solution( f_x , bound , xt ) || xt.empty() )
   return;
  // a Modification come since the solve, which c may already have, is
  // processed by the next compute(), not applied to c [see restore below]
  if( mod_back() )
   return;
  }

 double cn = 0;
 for( auto cj : c )
  cn += cj * cj;
 cn = std::sqrt( cn );

 // the reserved columns d_j of the integer variables rounded strictly
 // within their bounds, each one with the reserved rows 2 t and 2 t + 1,
 // and the row of the cutoff after them [see reserved_slots()]
 const int nslot = f_pump_cols;
 const bool slots = ( f_pump_rows > 2 * nslot ) &&
                    can_write_reserved_slots();
 if( ( ! slots ) && ( ! f_slots_warned ) && f_log )
  for( std::size_t k = 0 ; k < nint ; ++k )
   if( up[ k ] - lo[ k ] > 1 ) {
    f_slots_warned = true;
    *f_log << "MILPRelaxationSolver: the feasibility pump leaves out of "
	   << "the distance the integer variables rounded within their "
	   << "bounds, " << ( f_pump_rows ?
			      "the back-end cannot write the reserved rows" :
			      "until the problem is loaded again" )
	   << std::endl;
    break;
    }

 // the integer part of a rounding, for the cycles
 const auto key = [ & ]( const std::vector< double > & x ) {
  std::size_t h = nint;
  for( auto col : v_int_col )
   h ^= std::hash< double >()( x[ col ] ) + 0x9e3779b97f4a7c15ULL +
        ( h << 6 ) + ( h >> 2 );
  return( h );
  };

 // the component k of the rounding one step towards xj, or away from the
 // bound it is at if xj is the same
 const auto step = [ & ]( std::vector< double > & r , std::size_t k ,
			  double xj ) {
  double & rj = r[ v_int_col[ k ] ];
  const double d = xj > rj ? 1 : xj < rj ? -1 : rj > lo[ k ] ? -1 : 1;
  rj = std::clamp( rj + d , lo[ k ] , up[ k ] );
  };

 // the pump and the solve of the relaxation after it are within the
 // dblMaxTime of compute(), counted from its start [see
 // MILPSolver::time_left()]: the solves of the pump leave aside as long as
 // compute() has taken so far, and at least a tenth of dblMaxTime, which
 // the solve of the relaxation, started from its State, should not need
 // more than, and the pump does not start if no more than that is left
 const double maxt = get_dbl_par( dblMaxTime );
 const bool timed = ( maxt < Inf< double >() );
 const double spent = timed ? time_spent() : 0;
 const double reserve = timed ? std::max( spent , maxt / 10 ) : 0;
 if( timed && ( maxt - spent <= reserve ) )
  return;
 f_keep_start = true;
 f_time_reserve = reserve;
 struct Clock {
  MILPRelaxationSolver & s;
  ~Clock() { s.f_keep_start = false; s.f_time_reserve = 0; }
  } clock{ *this };

 // the solves of the pump have no cutoff, their Objective being another
 // (the row of the cutoff takes its place); the reserved columns and rows,
 // the costs, the cutoffs and the State of the relaxation are given back,
 // and the relaxation is solved again, also if the pump throws; the
 // Modification that come meanwhile wait in the queue [see
 // MILPSolver::write_obj_coefs()], and that solve applies them to c
 const double upc = get_dbl_par( dblUpCutOff );
 const double lwc = get_dbl_par( dblLwCutOff );
 std::unique_ptr< State > state( get_State() );
 bool written = false;

 // what is written in the reserved columns and rows, to be taken away: the
 // slot of each integer variable (-1 if none), whether it is active and at
 // which rounding, the entries of the rows and the rows and the columns
 // whose data is not the inert one
 std::vector< int > slot_of( nint , -1 );
 std::vector< char > active;  // by slot taken, in the order taken
 std::vector< double > at;
 std::vector< int > er , ec;  // the entries
 std::vector< int > wr , wc;  // the rows and the columns written
 const int frow = first_reserved_row() + f_pump_row0;
 const int fcol = first_reserved_col() + f_pump_col0;
 const auto empty_slots = [ & ] {
  if( ! er.empty() )
   write_reserved_coefs( er , ec , std::vector< double >( er.size() , 0 ) );
  if( ! wr.empty() )
   write_reserved_rhs( wr , std::vector< double >( wr.size() ,
					      Inf< double >() ) );
  if( ! wc.empty() )
   write_reserved_col_bounds( wc , std::vector< double >( wc.size() , 0 ) ,
			 std::vector< double >( wc.size() , 0 ) );
  er.clear();
  ec.clear();
  wr.clear();
  wc.clear();
  };

 const auto restore = [ & ] {
  set_par( dblUpCutOff , upc );
  set_par( dblLwCutOff , lwc );
  if( ! written )
   return;
  empty_slots();
  give_back_obj_coefs( c );
  if( state )
   put_State( *state );
  f_time_reserve = 0;
  f_status = MILPSolver::compute( false );
  };

 try {
  const double s = f_max ? -1 : 1;
  std::vector< double > cost( c.size() );
  std::vector< double > x , xn;
  std::vector< std::pair< std::size_t , double > > seen;
  std::uniform_real_distribution< double > rho( -0.3 , 0.7 );
  double alpha = f_pump_alpha;

  // the row of the cutoff, s c x <= s ( zbar - constant ) - delta, if
  // there is an incumbent
  const double zbar = f_max ? lwc : upc;
  if( slots && std::isfinite( zbar ) && ( cn > 0 ) ) {
   const int row = frow + 2 * nslot;
   std::vector< double > ev;
   for( std::size_t j = 0 ; j < c.size() ; ++j )
    if( c[ j ] != 0 ) {
     er.push_back( row );
     ec.push_back( int( j ) );
     ev.push_back( s * c[ j ] );
     }
   written = true;
   wr.push_back( row );
   if( ( ! write_reserved_coefs( er , ec , ev ) ) ||
       ( ! write_reserved_rhs( wr , { s * ( zbar - constant_value ) -
				  objective_slack( zbar ) } ) ) )
    throw( std::logic_error( _prfx + "the row of the cutoff is refused" ) );
   }

  for( int it = 0 ; it < f_pump_iter ; ++it , alpha *= f_pump_decay ) {
   if( timed && ( time_left( maxt ) <= 0 ) )
    break;
   // the back-end may have bound the free rows meanwhile [see
   // MILPSolver::can_write_reserved_slots()]
   if( slots && ( ! can_write_reserved_slots() ) )
    break;

   // the costs of the distance from xt, and those of the Objective; a
   // variable rounded within its bounds takes its slot, or the first free
   // one, which it keeps until the end of the pump
   std::fill( cost.begin() , cost.end() , 0 );
   std::size_t nd = 0;
   std::vector< int > sr , sc , br , bc;
   std::vector< double > sv , sb , bl , bu;
   for( std::size_t k = 0 ; k < nint ; ++k ) {
    if( lo[ k ] >= up[ k ] )
     continue;
    const int col = v_int_col[ k ];
    const double xj = xt[ col ];
    int t = slot_of[ k ];
    if( ( xj == lo[ k ] ) || ( xj == up[ k ] ) ) {
     cost[ col ] = s * ( 1 - alpha ) * ( xj == lo[ k ] ? 1 : -1 );
     ++nd;
     if( ( t >= 0 ) && active[ t ] ) {  // the slot is inert again
      active[ t ] = false;
      br.insert( br.end() , { frow + 2 * t , frow + 2 * t + 1 } );
      sb.insert( sb.end() , { Inf< double >() , Inf< double >() } );
      bc.push_back( fcol + t );
      bl.push_back( 0 );
      bu.push_back( 0 );
      }
     continue;
     }
    if( ! slots )
     continue;
    if( t < 0 ) {
     if( int( active.size() ) >= nslot )
      continue;  // no slot left
     t = slot_of[ k ] = int( active.size() );
     active.push_back( false );
     at.push_back( 0 );
     const int r = frow + 2 * t;
     const int d = fcol + t;
     sr.insert( sr.end() , { r , r , r + 1 , r + 1 } );
     sc.insert( sc.end() , { col , d , col , d } );
     sv.insert( sv.end() , { 1 , -1 , -1 , -1 } );
     wr.insert( wr.end() , { r , r + 1 } );
     wc.push_back( d );
     }
    if( ( ! active[ t ] ) || ( at[ t ] != xj ) ) {
     br.insert( br.end() , { frow + 2 * t , frow + 2 * t + 1 } );
     sb.insert( sb.end() , { xj , -xj } );
     at[ t ] = xj;
     }
    if( ! active[ t ] ) {
     active[ t ] = true;
     bc.push_back( fcol + t );
     bl.push_back( 0 );
     bu.push_back( Inf< double >() );
     }
    cost[ fcol + t ] = s * ( 1 - alpha );
    ++nd;
    }
   if( ! sr.empty() ) {
    written = true;
    er.insert( er.end() , sr.begin() , sr.end() );
    ec.insert( ec.end() , sc.begin() , sc.end() );
    }
   if( ( ! write_reserved_coefs( sr , sc , sv ) ) ||
       ( ! write_reserved_rhs( br , sb ) ) ||
       ( ! write_reserved_col_bounds( bc , bl , bu ) ) )
    throw( std::logic_error( _prfx + "the reserved rows are refused" ) );
   if( ! nd )
    break;
   if( cn > 0 ) {
    const double w = alpha * std::sqrt( double( nd ) ) / cn;
    for( std::size_t j = 0 ; j < c.size() ; ++j )
     cost[ j ] += w * c[ j ];
    }
   if( ! write_obj_coefs( cost ) )
    break;
   written = true;

   set_par( dblUpCutOff , Inf< double >() );
   set_par( dblLwCutOff , - Inf< double >() );
   const int st = MILPSolver::compute( false );
   set_par( dblUpCutOff , upc );
   set_par( dblLwCutOff , lwc );
   if( st != kOK )
    break;
   get_col_solution( x );
   if( x.size() < f_x.size() )
    break;

   {
    BlockLock lck( f_Block , f_id , true );
    if( ! lck )
     throw( std::runtime_error( _prfx + "unable to read_lock the Block" ) );
    if( round_solution( x , bound , xn ) ) {
     f_pumped = true;
     break;
     }
    }
   if( xn.empty() )
    break;

   // a rounding that repeats the previous one moves the components
   // farthest from x by one towards it, one that repeats an older one with
   // about the same alpha restarts from a random perturbation
   bool same = true;
   for( auto col : v_int_col )
    if( xn[ col ] != xt[ col ] ) {
     same = false;
     break;
     }
   std::swap( xt , xn );
   const auto h = key( xt );
   bool restart = false;
   if( same ) {
    std::vector< std::pair< double , std::size_t > > far;
    for( std::size_t k = 0 ; k < nint ; ++k )
     if( lo[ k ] < up[ k ] )
      if( const double d = std::abs( x[ v_int_col[ k ] ] -
				     xt[ v_int_col[ k ] ] ) ; d > 0 )
       far.emplace_back( d , k );
    const auto t = std::min( far.size() , std::size_t( f_pump_perturb ) );
    std::partial_sort( far.begin() , far.begin() + t , far.end() ,
		       []( const auto & a , const auto & b ) {
			return( ( a.first > b.first ) ||
				( ( a.first == b.first ) &&
				  ( a.second < b.second ) ) ); } );
    for( std::size_t i = 0 ; i < t ; ++i )
     step( xt , far[ i ].second , x[ v_int_col[ far[ i ].second ] ] );
    restart = ( t == 0 );
    }
   else
    for( std::size_t i = 0 ; ( i + 1 < seen.size() ) && ( ! restart ) ; ++i )
     restart = ( seen[ i ].first == h ) &&
               ( std::abs( seen[ i ].second - alpha ) < 0.005 );
   if( restart )
    for( std::size_t k = 0 ; k < nint ; ++k ) {
     if( lo[ k ] >= up[ k ] )
      continue;
     const double xj = x[ v_int_col[ k ] ];
     if( std::abs( xj - xt[ v_int_col[ k ] ] ) +
	 std::max( rho( f_pump_rng ) , 0.0 ) > 0.5 )
      step( xt , k , xj );
     }
   seen.emplace_back( h , alpha );
   }
  }
 catch( ... ) {
  restore();
  throw;
  }
 restore();

 }  // end( MILPRelaxationSolver::pump )

/*--------------------------------------------------------------------------*/

bool MILPRelaxationSolver::objective_costs( std::vector< double > & c ) const
{
 c.assign( numcols , 0 );
 const auto add = [ & ]( const Variable * v , double a ) {
  const auto cv = memo_cast< const ColVariable * >( v );
  const int j = cv ? index_of_variable( cv ) : -1;
  if( ( j < 0 ) || ( j >= numcols ) )
   return( false );
  c[ j ] += a;
  return( true );
  };

 for( auto qb : v_BFS ) {
  if( is_objective_excluded( qb ) )
   continue;
  auto obj = memo_cast< const FRealObjective * >( qb->get_objective() );
  if( ( ! obj ) || ( ! obj->get_function() ) )
   continue;
  const auto it = f_obj_weight.find( qb );
  const double w = ( it == f_obj_weight.end() ? 1 : it->second );
  auto f = obj->get_function();
  if( auto lf = memo_cast< const LinearFunction * >( f ) ) {
   for( const auto & [ var , coeff ] : lf->get_v_var() )
    if( ! add( var , w * coeff ) )
     return( false );
   continue;
   }
  auto df = memo_cast< const DQuadFunction * >( f );
  if( ! df )
   return( false );
  if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
   QuadFunction::v_off_diag_term nd;
   qf->get_v_nd_var( nd );
   for( const auto & el : nd )
    if( std::get< 2 >( el ) != 0 )
     return( false );
   }
  for( const auto & el : df->get_v_var() )
   if( ( std::get< 2 >( el ) != 0 ) ||
       ( ! add( std::get< 0 >( el ) , w * std::get< 1 >( el ) ) ) )
    return( false );
  }
 return( true );

 }  // end( MILPRelaxationSolver::objective_costs )

/*--------------------------------------------------------------------------*/

std::pair< int , int > MILPRelaxationSolver::reserved_slots( void )
{
 // those of the pump come after those of MILPSolver
 const auto [ c , r ] = MILPSolver::reserved_slots();
 f_pump_col0 = c;
 f_pump_row0 = r;
 f_pump_cols = f_pump_rows = 0;
 if( ( f_round != 2 ) || ( relax_int_vars != 1 ) || CutSepPar ||
     ( ! can_write_obj_coefs() ) || ( ! can_write_reserved_slots() ) )
  return( std::make_pair( c , r ) );

 // the integer columns whose bounds in the Block are more than 1 apart,
 // those in the solver only being of a node
 int n = 0;
 const auto count = [ & ]( ColVariable & var ) {
  if( var.is_integer() ) {
   const auto bd = block_bounds( var );
   if( bd[ 1 ] - bd[ 0 ] > 1 )
    ++n;
   }
  };
 for( auto qb : v_BFS )
  for( auto groups : { & qb->get_static_variable_groups() ,
		       & qb->get_dynamic_variable_groups() } )
   for( const auto & group : *groups )
    if( group )
     group->for_each_as< ColVariable >( count );

 f_pump_cols = n;
 f_pump_rows = 2 * n + 1;
 return( std::make_pair( c + f_pump_cols , r + f_pump_rows ) );

 }  // end( MILPRelaxationSolver::reserved_slots )

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::pump_warn( const std::string & why )
{
 if( f_pump_warned )
  return;
 f_pump_warned = true;
 if( f_log )
  *f_log << "MILPRelaxationSolver: intRoundRelaxation 2 taken as 1, "
	 << why << std::endl;
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPRelaxationSolver::node_bounds(
		    const ColVariable & var , std::array< bool , 2 > & con ) const
{
 auto bd = MILPSolver::get_problem_bounds( var );
 con = { side_bound( var , false ) != nullptr ,
	 side_bound( var , true ) != nullptr };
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
				    b , f_depth + 1 ) );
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
