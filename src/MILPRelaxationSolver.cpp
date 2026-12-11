/*--------------------------------------------------------------------------*/
/*---------------------- File MILPRelaxationSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the MILPRelaxationSolver class.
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
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>

#include "MILPRelaxationSolver.h"

#include "OneVarConstraint.h"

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

SMSpp_insert_in_factory_cpp_0( MILPRelaxationSolver );

SMSpp_insert_in_factory_cpp_0( MILPRelaxationChange );

/*--------------------------------------------------------------------------*/
/*--------------------------- METHODS OF Solver ----------------------------*/
/*--------------------------------------------------------------------------*/

MILPRelaxationSolver::~MILPRelaxationSolver()
{
 delete f_inner;
 }

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::set_Block( Block * block )
{
 if( f_Block == block )
  return;
 Solver::set_Block( block );
 if( f_inner )
  f_inner->set_Block( block );
 f_rule.reset();
 f_status = kError;
 f_x.clear();
 f_integral = false;
 f_pending.reset();
 f_estimates.clear();
 }

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::add_Modification( sp_Mod & mod )
{
 if( f_inner && mod->is_of_concern_to( f_inner->concerned_by() ) )
  f_inner->add_Modification( mod );
 }

/*--------------------------------------------------------------------------*/

int MILPRelaxationSolver::compute( bool changedvars )
{
 static const std::string _prfx = "MILPRelaxationSolver::compute: ";

 if( ! f_Block )
  throw( std::logic_error( _prfx + "no Block" ) );
 if( ! f_inner )
  throw( std::logic_error( _prfx + "no inner Solver [see "
			   "strInnerSolverName]" ) );
 if( f_inner->get_int_par( MILPSolver::intRelaxIntVars ) != 1 )
  throw( std::invalid_argument( _prfx + "the inner Solver must have "
				"intRelaxIntVars == 1" ) );

 f_max = ( f_Block->get_objective_sense() == Objective::eMax );
 f_x.clear();
 f_integral = false;
 f_estimates.clear();
 f_lb = - Inf< OFValue >();
 f_ub = Inf< OFValue >();
 f_value = 0;

 f_status = f_inner->compute( changedvars );
 f_iter = f_inner->get_elapsed_iterations();

 if( f_status == kInfeasible ) {
  if( f_max )
   f_ub = - Inf< OFValue >();
  else
   f_lb = Inf< OFValue >();
  }
 else
  if( ( f_status >= kOK ) && ( f_status < kError ) ) {
   f_lb = f_inner->get_lb();
   f_ub = f_inner->get_ub();
   // the safe bound does not depend on the tolerances of the back-end, but
   // it is - infinity with an unbounded variable that the duals price
   const double safe = f_inner->get_safe_bound();
   if( std::isfinite( safe ) ) {
    if( f_max )
     f_ub = safe;
    else
     f_lb = safe;
    }
   // a solve stopped at the cutoff has proven the relaxation beyond it,
   // whatever bound the back-end has at the stop
   if( f_status == kCutOff ) {
    if( f_max )
     f_ub = std::min( f_ub , OFValue( f_lw_cutoff ) );
    else
     f_lb = std::max( f_lb , OFValue( f_up_cutoff ) );
    }
   }

 // the bound of a child just after its father branched is an observation
 // of the pseudocost of the variable branched upon [see intBranchEstimate]
 const double bound = f_max ? f_ub : f_lb;
 if( f_pending ) {
  const auto & b = *f_pending;
  if( std::isfinite( bound ) )
   f_rule.observe( b.col , b.dir , b.moved , b.node , bound , f_max );
  f_pending.reset();
  }

 if( ! solved( f_status ) )
  return( f_status );

 try {
  f_inner->get_col_solution( f_x );
  }
 catch( const std::exception & ) {
  f_x.clear();
  }
 if( f_x.empty() )
  return( f_status );
 f_value = f_inner->get_var_value();

 sync_columns();
 const double tol = f_inner->get_dbl_par( MILPSolver::dblIntFeasTol );
 f_integral = ( f_status == kOK );
 for( auto col : v_int_col )
  if( std::abs( f_x[ col ] - std::round( f_x[ col ] ) ) > tol ) {
   f_integral = false;
   break;
   }

 return( f_status );

 }  // end( MILPRelaxationSolver::compute )

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::get_var_solution( Configuration * solc )
{
 if( f_x.empty() || ( ! f_inner ) )
  return;
 if( ! f_integral ) {
  f_inner->write_var_solution( f_x , solc );
  return;
  }
 auto x = f_x;
 for( auto col : v_int_col )
  x[ col ] = std::round( x[ col ] );
 f_inner->write_var_solution( x , solc );
 }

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
  case( intStrongCands ):   f_rule.set_strong_cands( value ); break;
  case( intBranchEstimate ): f_rule.set_estimate( value ); break;
  default:                  Solver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblMaxTime ):  f_max_time = value; break;
  case( dblUpCutOff ): f_up_cutoff = value; break;
  case( dblLwCutOff ): f_lw_cutoff = value; break;
  default:             Solver::set_par( par , value ); return;
  }
 if( f_inner )
  f_inner->set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::set_par( idx_type par , std::string && value )
{
 switch( par ) {
  case( strInnerSolverName ): {
   std::string name( SMSpp_classname_normalise( std::move( value ) ) );
   if( name == f_inner_name )
    break;
   MILPSolver * inner = nullptr;
   if( ! name.empty() ) {
    auto s = Solver::new_Solver( name );
    inner = dynamic_cast< MILPSolver * >( s );
    if( ! inner ) {
     delete s;
     throw( std::invalid_argument( "MILPRelaxationSolver::set_par: " +
				   name + " is not a :MILPSolver" ) );
     }
    }
   delete f_inner;
   f_inner = inner;
   f_inner_name = std::move( name );
   if( ! f_inner )
    break;
   f_inner->set_par( dblMaxTime , f_max_time );
   f_inner->set_par( dblUpCutOff , f_up_cutoff );
   f_inner->set_par( dblLwCutOff , f_lw_cutoff );
   apply_inner_ComputeConfig();
   if( f_Block )
    f_inner->set_Block( f_Block );
   break;
   }
  case( strInnerSolverCfg ):
   if( f_inner_cfg != value ) {
    std::swap( f_inner_cfg , value );
    try {
     apply_inner_ComputeConfig();
     }
    catch( ... ) {  // a ComputeConfig that is not applied is not kept
     f_inner_cfg = std::move( value );
     throw;
     }
    }
   break;
  case( strStrongLog ):     f_rule.set_strong_log( std::move( value ) ); break;
  case( strBranchModel ):   f_rule.set_branch_model( std::move( value ) );
                            break;
  case( strEstimateModel ): f_rule.set_estimate_model( std::move( value ) );
                            break;
  default:                  Solver::set_par( par , std::move( value ) );
  }
 }

/*--------------------------------------------------------------------------*/

int MILPRelaxationSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intBranchStrategy ): return( eMostFractional );
  case( intStrongCands ):    return( 10 );
  case( intBranchEstimate ): return( 0 );
  default:                   return( Solver::get_dflt_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

int MILPRelaxationSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intBranchStrategy ): return( f_rule.get_strategy() );
  case( intStrongCands ):    return( f_rule.get_strong_cands() );
  case( intBranchEstimate ): return( f_rule.get_estimate() );
  default:                   return( Solver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double MILPRelaxationSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ):  return( f_max_time );
  case( dblUpCutOff ): return( f_up_cutoff );
  case( dblLwCutOff ): return( f_lw_cutoff );
  default:             return( Solver::get_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::get_dflt_str_par( idx_type par )
 const
{
 static const std::string empty;
 if( ( par >= strInnerSolverName ) && ( par < strLastMRSPar ) )
  return( empty );
 return( Solver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::get_str_par( idx_type par ) const
{
 switch( par ) {
  case( strInnerSolverName ): return( f_inner_name );
  case( strInnerSolverCfg ):  return( f_inner_cfg );
  case( strStrongLog ):       return( f_rule.get_strong_log() );
  case( strBranchModel ):     return( f_rule.get_branch_model() );
  case( strEstimateModel ):   return( f_rule.get_estimate_model() );
  default:                    return( Solver::get_str_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPRelaxationSolver::int_par_str2idx(
					     const std::string & name ) const
{
 if( name == "intBranchStrategy" ) return( intBranchStrategy );
 if( name == "intStrongCands" )    return( intStrongCands );
 if( name == "intBranchEstimate" ) return( intBranchEstimate );
 return( Solver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::int_par_idx2str( idx_type par )
 const
{
 static const std::array< std::string , 3 > names = {
  "intBranchStrategy" , "intStrongCands" , "intBranchEstimate" };
 if( ( par >= intBranchStrategy ) && ( par < intLastMRSPar ) )
  return( names[ par - intBranchStrategy ] );
 return( Solver::int_par_idx2str( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPRelaxationSolver::str_par_str2idx(
					     const std::string & name ) const
{
 if( name == "strInnerSolverName" ) return( strInnerSolverName );
 if( name == "strInnerSolverCfg" )  return( strInnerSolverCfg );
 if( name == "strStrongLog" )       return( strStrongLog );
 if( name == "strBranchModel" )     return( strBranchModel );
 if( name == "strEstimateModel" )   return( strEstimateModel );
 return( Solver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPRelaxationSolver::str_par_idx2str( idx_type par )
 const
{
 static const std::array< std::string , 5 > names = {
  "strInnerSolverName" , "strInnerSolverCfg" , "strStrongLog" ,
  "strBranchModel" , "strEstimateModel" };
 if( ( par >= strInnerSolverName ) && ( par < strLastMRSPar ) )
  return( names[ par - strInnerSolverName ] );
 return( Solver::str_par_idx2str( par ) );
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

 return( chg->apply( f_Block , doUndo ) );
 }

/*--------------------------------------------------------------------------*/

std::vector< Change * > MILPRelaxationSolver::branch( void )
{
 f_estimates.clear();
 if( f_x.empty() || f_integral || ( ! f_inner ) )
  return( std::vector< Change * >() );

 auto cands = candidates();
 if( cands.empty() )
  return( std::vector< Change * >() );
 f_rule.count_call();

 const double node = f_max ? f_ub : f_lb;
 const BranchingRule::Fixed fixed = [ this ] { return( fixed_fraction() ); };

 std::size_t pos = 0;
 if( f_rule.get_strategy() == eStrongBranching ) {
  // each child starts from the State of the node, which the inner Solver
  // has again afterwards [see get_State()]
  std::shared_ptr< const State > state( f_inner->get_State() );
  ScopeExit restore( [ & ] {
   if( state )
    f_inner->put_State( *state );
   } );
  pos = f_rule.choose( cands , node , f_max , fixed ,
		       evaluator( cands , state ) );
  }
 else
  pos = f_rule.choose( cands , node , f_max , fixed , nullptr );

 const auto & bc = cands[ pos ];
 auto ch = children( bc );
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

Solution * MILPRelaxationSolver::get_true_solution( Configuration * solc )
{
 if( ! f_integral )
  return( nullptr );

 f_Block->lock( this );
 get_true_var_solution( solc );
 auto solution = f_Block->get_Solution( solc , false );
 f_Block->unlock( this );
 return( solution );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::sync_columns( void )
{
 v_int_col.clear();
 v_int_var.clear();
 const int n = f_inner->get_numcols();
 for( int i = 0 ; i < n ; ++i ) {
  auto var = f_inner->variable_with_index( i );
  if( var && var->is_integer() ) {
   v_int_col.push_back( i );
   v_int_var.push_back( var );
   }
  }
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPRelaxationSolver::node_bounds(
					     const ColVariable & var ,
					     std::array< bool , 2 > & con )
{
 std::array< double , 2 > bd = { var.get_lb() , var.get_ub() };
 con = { false , false };
 for( Block::Index i = 0 ; i < var.get_num_active() ; ++i ) {
  auto dep = var.get_active( i );
  if( auto c = dynamic_cast< const BoxConstraint * >( dep ) ) {
   bd[ 0 ] = std::max( bd[ 0 ] , double( c->get_lhs() ) );
   bd[ 1 ] = std::min( bd[ 1 ] , double( c->get_rhs() ) );
   con = { true , true };
   }
  else
   if( auto c = dynamic_cast< const LBConstraint * >( dep ) ) {
    bd[ 0 ] = std::max( bd[ 0 ] , double( c->get_lhs() ) );
    con[ 0 ] = true;
    }
   else
    if( auto c = dynamic_cast< const UBConstraint * >( dep ) ) {
     bd[ 1 ] = std::min( bd[ 1 ] , double( c->get_rhs() ) );
     con[ 1 ] = true;
     }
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
 const double tol = f_inner->get_dbl_par( MILPSolver::dblIntFeasTol );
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
					     const BranchCandidate & bc ) const
{
 static const std::string _prfx = "MILPRelaxationSolver::children: ";

 const auto it = std::lower_bound( v_int_col.begin() , v_int_col.end() ,
				   int( bc.id ) );
 if( ( it == v_int_col.end() ) || ( *it != int( bc.id ) ) )
  throw( std::logic_error( _prfx + "column " + std::to_string( bc.id ) +
			   " is not an integer one" ) );
 const auto & var = *v_int_var[ it - v_int_col.begin() ];

 std::array< bool , 2 > con;
 const auto bd = node_bounds( var , con );
 const double node = f_max ? f_ub : f_lb;
 const double dn = std::floor( bc.value );
 const double up = std::ceil( bc.value );

 // a side with no Constraint is changed by fixing the variable, which its
 // type has to allow: the other side of the type is then the integer next
 // to the value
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
 return( [ this , & cands , state ]( std::size_t i ) {
  std::array< double , 2 > bounds;
  const auto ch = children( cands[ i ] );
  std::array< std::unique_ptr< Change > , 2 > own = {
   std::unique_ptr< Change >( ch[ 0 ] ) ,
   std::unique_ptr< Change >( ch[ 1 ] ) };
  for( int dir = 0 ; dir < 2 ; ++dir ) {
   std::unique_ptr< Change > undo( own[ dir ]->apply( f_Block , true ) );
   ScopeExit back( [ & ] { undo->apply( f_Block , false ); } );
   if( state )
    f_inner->put_State( *state );
   const int status = f_inner->compute( false );
   f_iter += f_inner->get_elapsed_iterations();
   if( ( status == kInfeasible ) || ( status == kCutOff ) )
    bounds[ dir ] = f_max ? - Inf< double >() : Inf< double >();
   else
    if( ( status >= kOK ) && ( status < kError ) ) {
     bounds[ dir ] = f_max ? f_inner->get_ub() : f_inner->get_lb();
     const double safe = f_inner->get_safe_bound();
     if( std::isfinite( safe ) )
      bounds[ dir ] = safe;
     }
    else  // not evaluated [see BranchingRule::Evaluator]
     bounds[ dir ] = std::numeric_limits< double >::quiet_NaN();
   }
  return( bounds );
  } );

 }  // end( MILPRelaxationSolver::evaluator )

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

void MILPRelaxationSolver::apply_inner_ComputeConfig( void )
{
 if( f_inner_cfg.empty() || ( ! f_inner ) )
  return;

 auto c = Configuration::deserialize( f_inner_cfg );
 auto cc = dynamic_cast< ComputeConfig * >( c );
 if( ! cc ) {
  delete c;
  throw( std::invalid_argument(
		"MILPRelaxationSolver::apply_inner_ComputeConfig: " +
		f_inner_cfg + " is not a readable ComputeConfig" ) );
  }

 f_inner->set_ComputeConfig( cc );
 delete cc;

 }  // end( MILPRelaxationSolver::apply_inner_ComputeConfig )

/*--------------------------------------------------------------------------*/
/*------------------- End File MILPRelaxationSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
