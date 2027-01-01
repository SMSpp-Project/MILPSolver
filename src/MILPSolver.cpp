/*--------------------------------------------------------------------------*/
/*-------------------------- File MILPSolver.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the MILPSolver class.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Niccolo' Iardella \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Niccolo' Iardella, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------------------- MACROS -----------------------------------*/
/*--------------------------------------------------------------------------*/
/* If the macro MILPSolver_DEBUG is externally defined, then some costly
 * checks on the data structures of MILPSolver are performed and debug
 * information printed. Also, the method check_status() is defined and
 * used to check the whole set of data structures. */

#ifdef MILPSolver_DEBUG
 #include <queue>
 #define DEBUG_LOG( stuff ) std::cout << "[MILPSolver DEBUG] " << stuff
#else
 #define DEBUG_LOG( stuff )
#endif

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cassert>

#include <map>

#include <cmath>

#include <cstdint>

#include <set>

#include <LinearFunction.h>
#include <PolyhedralFunction.h>
#include <C05Function.h>

#include <iostream>

#include <functional>

#include <system_error>

#include <cstdlib>

#include <mutex>

#include <numeric>

#include <thread>

#include <vector>

#include "MILPSolver.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------- FACTORY MANAGEMENT ----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( MILPSolver );

SMSpp_insert_in_factory_cpp_0( MILPSolverState );

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF MILPSolverState -----------------------*/
/*--------------------------------------------------------------------------*/

void MILPSolverState::deserialize( const netCDF::NcGroup & group )
{
 auto sa = group.getAtt( "MILPS_Solver" );
 if( sa.isNull() )
  throw( std::logic_error( "MILPSolverState::deserialize: MILPS_Solver not "
			   "found" ) );
 sa.getValues( solver );

 auto read = [ & group ]( const char * dim , const char * var ,
			  std::vector< int > & v ) {
  v.clear();
  auto d = group.getDim( dim );
  if( d.isNull() || ( d.getSize() == 0 ) )
   return;
  auto nv = group.getVar( var );
  if( nv.isNull() )
   throw( std::logic_error( std::string( "MILPSolverState::deserialize: " )
			    + var + " not found" ) );
  v.resize( d.getSize() );
  nv.getVar( v.data() );
  };
 read( "MILPS_NumCol" , "MILPS_ColStat" , col_stat );
 read( "MILPS_NumRow" , "MILPS_RowStat" , row_stat );

 bnd_col.clear();
 bnd_lb.clear();
 bnd_ub.clear();
 auto d = group.getDim( "MILPS_NumBnd" );
 if( d.isNull() || ( d.getSize() == 0 ) )
  return;
 auto get = [ & group , & d ]( const char * var , auto & v ) {
  auto nv = group.getVar( var );
  if( nv.isNull() )
   throw( std::logic_error( std::string( "MILPSolverState::deserialize: " )
			    + var + " not found" ) );
  v.resize( d.getSize() );
  nv.getVar( v.data() );
  };
 get( "MILPS_BndCol" , bnd_col );
 get( "MILPS_BndLB" , bnd_lb );
 get( "MILPS_BndUB" , bnd_ub );
 }

/*--------------------------------------------------------------------------*/

void MILPSolverState::serialize( netCDF::NcGroup & group ) const
{
 State::serialize( group );

 group.putAtt( "MILPS_Solver" , solver );
 auto write = [ & group ]( const char * dim , const char * var ,
			   const std::vector< int > & v ) {
  auto d = group.addDim( dim , v.size() );
  if( ! v.empty() )
   group.addVar( var , netCDF::NcInt() , d ).putVar( v.data() );
  };
 write( "MILPS_NumCol" , "MILPS_ColStat" , col_stat );
 write( "MILPS_NumRow" , "MILPS_RowStat" , row_stat );

 if( bnd_col.empty() )
  return;
 auto d = group.addDim( "MILPS_NumBnd" , bnd_col.size() );
 group.addVar( "MILPS_BndCol" , netCDF::NcInt() , d ).putVar( bnd_col.data() );
 group.addVar( "MILPS_BndLB" , netCDF::NcDouble() , d ).putVar(
							       bnd_lb.data() );
 group.addVar( "MILPS_BndUB" , netCDF::NcDouble() , d ).putVar(
							       bnd_ub.data() );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- FUNCTIONS ----------------------------------*/
/*--------------------------------------------------------------------------*/

template< typename T >
std::string log_vector( const std::vector< T > & v, int limit = 10 );

template<>
std::string log_vector( const std::vector< char > & v, int limit );

/*--------------------------------------------------------------------------*/
/*-------------------------------- SET_BLOCK -------------------------------*/
/*--------------------------------------------------------------------------*/

void MILPSolver::set_Block( Block * block )
{
 if( f_Block == block )  // registering to the same Block
  return;                // cowardly and silently return

 Solver::set_Block( block );

 clear_cut_pool();  // the pool is made of rows of the previous Block
 f_col_bounds.clear();  // and so are the bounds in the solver only

 if( block ) {
  // generate abstract representation, unlocking the Block if it throws
  BlockLock lck( block , f_id );
  if( ! lck )
   throw( std::runtime_error(
              "MILPSolver::set_Block: unable to lock the Block" ) );

  block->generate_abstract_variables();
  block->generate_abstract_constraints();
  block->generate_objective();

  lck.unlock();

  PhaseTimer timer( *this , ePhaseModel );
  load_problem();
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------------- CLEAR/LOAD -------------------------------*/
/*--------------------------------------------------------------------------*/

void MILPSolver::clear_problem( unsigned int what )
{
 f_bounds_only = false;  // no basis of the problem that comes next
 f_cert.ready = false;
 f_cert_answer = 0;

 // clear() keeps the capacity, i.e., a second copy of the model next to the
 // one of the back-end for as long as the Solver lives: it is given back,
 // unless the vectors are about to be filled again [see load_problem()]
 const bool keep = what & 16u;
 auto release = [ keep ]( auto & v ) {
  v.clear();
  if( ! keep )
   v.shrink_to_fit();
  };

 if( what & 1u ) {
  f_csc_track = false;  // the matrix is no longer kept up to date
  reset_pending_structure();
  release( matbeg );
  release( matcnt );
  release( matind );
  release( matval );
  release( xctype );
  release( q_part );

  for( auto & i: colname )
   delete[] i;
  for( auto & i: rowname )
   delete[] i;
  release( colname );
  release( rowname );
  }

 if( what & 2u ) {
  release( objective );
  release( q_objective );
  release( ndq_objective );
  release( ndq_rowind );
  release( ndq_colind );
  }

 if( what & 4u ) {
  release( sense );
  release( rhs );
  release( rngval );
  }

 if( what & 8u ) {
  release( lb );
  release( ub );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::load_problem( void )
{
 load_refused = false;  // a new problem, which has not been refused yet
 f_bounds_only = false;  // no basis of this problem yet
 f_cert.ready = false;
 f_cert_answer = 0;
 f_obj_written = false;  // the costs of the Block

 // the vectors are filled anew, also when a load refused before has left
 // them filled [see refuse()]
 MILPSolver::clear_problem( 31 );

 // the columns and rows of the problem loaded before, by address, for
 // previous_column_index() and previous_row_index(); the addresses are only
 // compared, never followed, since the Block may have deleted them
 // (for a back-end that changes the structure in place, the indices of
 // the problem it has last read [see consumed_changes()], to which those of
 // now are mapped)
 std::unordered_map< const ColVariable * , int > old_col;
 std::unordered_map< const FRowConstraint * , int > old_row;
 const bool composed = f_prev_current &&
                       ( v_prev_col.size() == std::size_t( numcols ) ) &&
                       ( v_prev_row.size() == std::size_t( numrows ) );
 if( ! composed ) {
  prev_numcols = numcols;
  prev_numrows = numrows;
  }
 old_col.reserve( numcols );
 for( int j = 0 ; j < numcols ; ++j )
  if( auto var = variable_with_index( j ) )
   if( const int pj = composed ? v_prev_col[ j ] : j ; pj >= 0 )
    old_col.emplace( var , pj );
 old_row.reserve( numrows );
 for( int i = 0 ; i < numrows ; ++i )
  if( auto con = constraint_with_index( i ) )
   if( const int pi = composed ? v_prev_row[ i ] : i ; pi >= 0 )
    old_row.emplace( con , pi );
 f_prev_current = false;

 // Clean any left-up structures, keeping their memory for the new ones
 clear_problem( 31 );
 f_inverted_rows.clear();
 f_changed = kAll;

 // all the dynamic Constraint of the Block are read as rows, those of the
 // pool as well
 clear_cut_pool();

 // the ConeConstraint are read again, each one in a new slot, and what the
 // queue had recorded about them is of no use any more
 clear_cone_queue();
 v_cone.clear();
 m_cone_slot.clear();
 v_cone_free.clear();

 numrows = 0;
 numcols = 0;
 static_vars = 0;
 static_cons = 0;
 static_quadcons = 0;
 f_rsv_cols = f_fake_cols = 0;
 f_rsv_rows = f_fake_rows = 0;
 constant_value = 0;
 f_out_vars.clear();
 f_out_shift.clear();
 f_out_fun.clear();
 Index nzelements = 0;
 Index nst_linrow = 0;
 Index nst_quadrow = 0;
 Index ndy_linrow = 0;
 Index ndy_quadrow = 0;

 int_vars = 0;
 numquadrows = 0;
 numnnzq = 0;
 objsense = 0;

 // locking the Block: the read-lock is released however this method is
 // left, also by an exception (say, std::bad_alloc on a large Block)
 BlockLock rlock( f_Block , f_id , true );
 if( ! rlock )
  throw( std::runtime_error(
             "MILPSolver::load_problem: unable to lock the Block" ) );

 // construct the set of involved Block in BFS order, skipping any
 // sub-Block marked as ignored. The exclusion list is owned by the
 // Solver base (Solver::f_excluded) and stored as the *minimal*
 // user-supplied set (no eager descendant enumeration): the literal
 // .count() test at every immediate child is therefore sufficient,
 // because once a child is excluded its subtree is never enqueued and
 // the BFS naturally prunes (no need to walk the father chain here)
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 const auto & ignored = get_excluded_blocks();

 v_BFS.clear();
 BFS_set.clear();
 if( ignored.count( f_Block ) == 0 )
  v_BFS.push_back( f_Block );
 for( Index i = 0 ; i < v_BFS.size() ; ++i )
  for( auto el : v_BFS[ i ]->get_nested_Blocks() )
   if( ignored.count( el ) == 0 )
    v_BFS.push_back( el );

 refresh_weights();

 v_BFS.shrink_to_fit();

 BFS_set.insert( v_BFS.begin() , v_BFS.end() );

 // count variables and constraints - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // note that we only count FRowConstraint, but we also allow
 // OneVarConstraint which are used to set bounds but do not produce any row
 // in the coefficient matrix. for this reason we don't throw exception if
 // the constraint is not a FRowConstraint (we should check if it is a
 // OneVarConstraint and throw exception if not, but this is pesky because
 // we'd need to check all derived classes to OneVarConstraint so we avoid
 // it). conversely we only allow ColVariable, so we immediately throw
 // exception if any Variable, be it static or dynamic, is not a ColVariable

 // the bounds of the columns are read from the groups of OneVarConstraint
 // rather than from the active stuff of each column [see f_load_bound]
 f_load_bound.clear();
 f_load_bounds.clear();
 f_added_at.clear();
 const auto read_bounds = [ this ]( const BaseGroup & group ) {
  group.for_each_as< OneVarConstraint >( [ this ]( OneVarConstraint & b ) {
    if( auto v = b.get_active_var( 0 ) )
     if( ! f_load_bound.try_emplace( v , & b ).second )
      f_load_bounds.insert( v );
    } );
  };

 Index num_block = 0;        // counter for the blocks
 Index row = 0;              // counter for the rows
 Index col = 0;              // counter for the columns
 Index static_con_grps = 0;  // counter for static constraint groups
 Index static_var_grps = 0;  // counter for static variable groups

 for( auto qb : v_BFS ) {
  DEBUG_LOG( "Processing Block " << num_block << " [" << qb << "]"
	     << std::endl );
  DEBUG_LOG( *qb << std::endl );

  // Static constraints
  for( const auto & group : qb->get_static_constraint_groups() ) {
   if( ( ! group ) || ( ! group->get_num_elements() ) )
    continue;   // an empty group says nothing about its type

   if( group->elements_are< FRowConstraint >() ) {
    const auto count = group->get_num_elements();
    numrows += count;
    static_cons += count;
    // a group of many arrays gives one run of contiguous elements per array
    static_con_grps += group->get_num_cells();
    continue;
    }

   // if it's not FRowConstraint, accept any OneVarConstraint silently: it is
   // read as the bounds of its Variable
   if( group->elements_are< OneVarConstraint >() ) {
    read_bounds( *group );
    continue;
    }

   // a ConeConstraint is not a row: the back-end loads it on its own
   if( group->elements_are< ConeConstraint >() ) {
    group->for_each_as< ConeConstraint >( [ this ]( ConeConstraint & c ) {
      v_cone.push_back( & c ); } );
    continue;
    }

   throw( std::invalid_argument(
              "MILPSolver::load_problem: static constraint is neither "
              "FRowConstraint, OneVarConstraint nor ConeConstraint" ) );
   }

  // Dynamic constraints
  for( const auto & group : qb->get_dynamic_constraint_groups() ) {
   if( ! group )
    continue;

   // an empty group holds nothing, and says nothing about the type of what
   // it will hold: a dynamic group starts empty and fills up later
   if( ! group->get_num_elements() )
    continue;

   if( group->elements_are< FRowConstraint >() ) {
    numrows += group->get_num_elements();
    continue;
    }

   // if it's not FRowConstraint, accept any OneVarConstraint silently
   if( group->elements_are< OneVarConstraint >() ) {
    read_bounds( *group );
    continue;
    }

   // a ConeConstraint is not a row: the back-end loads it on its own
   if( group->elements_are< ConeConstraint >() ) {
    group->for_each_as< ConeConstraint >( [ this ]( ConeConstraint & c ) {
      v_cone.push_back( & c ); } );
    continue;
    }

   throw( std::invalid_argument(
              "MILPSolver::load_problem: dynamic constraint is neither "
              "FRowConstraint, OneVarConstraint nor ConeConstraint" ) );
   }

  auto counter_static_lin_quad_row = [ this , & nst_linrow, & nst_quadrow ]
                              ( FRowConstraint & cons ) {
   if( memo_cast< LinearFunction * >( cons.get_function() ) )
    ++nst_linrow;
   else
    if( is_quad_function( cons.get_function() ) )
     ++nst_quadrow;
   };

  auto counter_dynamic_lin_quad_row = [ this , & ndy_linrow, & ndy_quadrow ]
                              ( FRowConstraint & cons ) {
   if( memo_cast< LinearFunction * >( cons.get_function() ) )
    ++ndy_linrow;
   else
    if( is_quad_function( cons.get_function() ) )
     ++ndy_quadrow;
   };

  for( const auto & group : qb->get_static_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( counter_static_lin_quad_row );

  for( const auto & group : qb->get_dynamic_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( counter_dynamic_lin_quad_row );

  // Fill number of quadratic rows
  numquadrows = nst_quadrow + ndy_quadrow;
  static_quadcons = nst_quadrow;

  for( const auto & group : qb->get_static_variable_groups() ) {
   if( ! group )
    continue;
   if( ! group->elements_are< ColVariable >() )
    throw( std::invalid_argument(
               "MILPSolver::load_problem: not a ColVariable" ) );
   const auto count = group->get_num_elements();
   numcols += count;
   static_vars += count;
   // a group of many arrays gives one run of contiguous elements per array
   static_var_grps += group->get_num_cells();
   }

  for( const auto & group : qb->get_dynamic_variable_groups() ) {
   if( ! group )
    continue;
   if( ! group->elements_are< ColVariable >() )
    throw( std::invalid_argument(
               "MILPSolver::load_problem: not a ColVariable" ) );
   numcols += group->get_num_elements();
   }

  ++num_block;
  }

 // with quadratic rows the matrix is by rows, and its entries are counted
 // here; without, they are counted along the rows [see
 // fill_columns_by_rows()]
 if( numquadrows != 0 ) {
  auto counter = [ this , & nzelements ]( ColVariable & var ) {
   // count each constraint the variable is active in ONCE: a variable may
   // appear more than once in the same constraint (so active_stuff() lists
   // it more than once), but it contributes a single matrix entry (with the
   // coefficients summed)
   get_active_constraints( var , f_scan_rows );
   std::sort( f_scan_rows.begin() , f_scan_rows.end() );
   nzelements += std::unique( f_scan_rows.begin() , f_scan_rows.end() )
                 - f_scan_rows.begin();
   };

  for( auto qb : v_BFS )
   for( auto groups : { & qb->get_static_variable_groups() ,
                        & qb->get_dynamic_variable_groups() } )
    for( const auto & group : *groups )
     if( group )
      group->for_each_as< ColVariable >( counter );
  }

 // the ConeConstraint the back-end does not take are refused before
 // anything is given to it
 try {
  for( auto c : v_cone )
   check_cone( *c , "MILPSolver::load_problem" );
  }
 catch( const std::invalid_argument & e ) {
  v_cone.clear();
  refuse( e.what() );  // the read-lock is released by rlock
  }
 m_cone_slot.reserve( v_cone.size() );
 for( int i = 0 ; i < int( v_cone.size() ) ; ++i )
  m_cone_slot.emplace( v_cone[ i ] , i );

 // the columns and rows reserved by the classes of the hierarchy, between
 // the static and the dynamic ones
 {
  const auto [ rc , rr ] = reserved_slots();
  if( ( rc < 0 ) || ( rr < 0 ) )
   throw( std::logic_error( "MILPSolver::load_problem: a negative number "
                            "of reserved columns or rows" ) );
  f_rsv_cols = rc;
  f_rsv_rows = rr;
  numcols += rc;
  numrows += rr;
  }

 DEBUG_LOG( "Number of blocks      = " << num_block << std::endl );
 DEBUG_LOG( "numrows (constraints) = " << numrows << " (S:" << static_cons
	    << "/D:" << numrows - static_cons << ")" << std::endl );
 DEBUG_LOG( "numcols (variables)   = " << numcols << " (S:" << static_vars
	    << "/D:" << numcols - static_vars << ")" << std::endl );
 DEBUG_LOG( "nzelements            = " << nzelements << std::endl );

 // MILP vectors allocation - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // The +1 is needed by generic interface

 // If no quadratic constraints are in the model, then the coefficient matrix
 // is grouped by columns. Otherwise, it is grouped by rows.
 if( numquadrows == 0 ) {
  matbeg.resize( numcols + 1, 0 );
  matbeg[ numcols ] = nzelements;
  matcnt.resize( numcols, 0 );
  }
 else {
  matbeg.resize( numrows + 1, 0 );
  matbeg[ numrows ] = nzelements;
  matcnt.resize( numrows , 0 );
  q_part.resize( numrows );
  }

 matind.resize( nzelements, 0 );
 matval.resize( nzelements, 0 );
 rhs.resize( numrows, 0 );
 rngval.resize( numrows, 0 );
 sense.resize( numrows, 0 );
 objective.resize( numcols, 0 );
 q_objective.resize( numcols, 0 );
 lb.resize( numcols, 0 );
 ub.resize( numcols, 0 );
 xctype.resize( numcols, 0 );
 colname.resize( numcols , nullptr );
 rowname.resize( numrows , nullptr );

 svar_to_idx.clear();
 idx_to_svar.clear();
 scon_to_idx.clear();
 idx_to_scon.clear();
 dvar_to_idx.clear();
 idx_to_dvar.clear();
 dcon_to_idx.clear();
 idx_to_dcon.clear();

 svar_to_idx.reserve( static_var_grps );
 idx_to_svar.reserve( static_var_grps );
 dvar_to_idx.reserve( numcols - static_vars );
 idx_to_dvar.reserve( numcols - static_vars );
 scon_to_idx.reserve( static_con_grps );
 idx_to_scon.reserve( static_con_grps );
 dcon_to_idx.reserve( numrows - static_cons );
 idx_to_dcon.reserve( numrows - static_cons );

 // Acccount also for link between variables and bound
 svar_to_bound.clear();
 dvar_to_bound.clear();
 m_more_bounds.clear();
 svar_to_bound.reserve( static_vars );
 dvar_to_bound.reserve( numcols - static_vars );

 /* Now we have to check wheter there are any quadratic constraints.
  * If this is the case, then matbeg, matcnt, ... will represent the
  * coefficient matrix by rows. Thus, we will firstly scan the variables
  * and after the constraints. Otherwise, if no quadratic costraints
  * are in the model, the coefficient matrix will be grouped by column,
  * and so we will firstly scan the constraint and after the variables. */

 if( numquadrows == 0 ) {
 // scan the static constraints - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 num_block = 0;
 // quad_row = nst_linrow + ndy_linrow;
 // quadratic rows starts after linear ones
 for( auto qb : v_BFS ) {
  Index set = 0;  // counter for the constraint groups

  for( const auto & group : qb->get_static_constraint_groups() ) {
   // Call specific function to scan the new group of Constraints
   if( group )
    scan_group< FRowConstraint >( *group , qb , num_block , set , row  );

   set++;
   }
  num_block++;
  }
 std::sort( scon_to_idx.begin() , scon_to_idx.end() );
 scan_reserved_rows( row );

 // scan the dynamic constraints- - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 num_block = 0;
 for( auto qb : v_BFS ) {
  int set = 0; // Counter for the constraint groups

  for( const auto & group : qb->get_dynamic_constraint_groups() ) {
   if( group )
    scan_dynamic_group< FRowConstraint >( *group , qb , num_block , set ,
                                        row );

   set++;
   }
  num_block++;
  }

 std::sort( dcon_to_idx.begin() , dcon_to_idx.end() );

 } // end if( numquadrows == 0 )

 // scan the static variables - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 num_block = 0;
 for( auto qb : v_BFS ) {
  Index set = 0;   // counter for the variable groups

  for( const auto & group : qb->get_static_variable_groups() ) {
   // Call specific function to scan the new group of Variables
   if( group )
    scan_group< ColVariable >( *group , qb , num_block , set , col  );

   set++;
   }
  num_block++;
  }

 std::sort( svar_to_idx.begin() , svar_to_idx.end() );
 scan_reserved_cols( col );

 // scan the dynamic variables- - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 num_block = 0;
 for( auto qb : v_BFS ) {
  Index set = 0;   // Counter for the variable groups

  for( const auto & group : qb->get_dynamic_variable_groups() ) {
   if( group )
    scan_dynamic_group< ColVariable >( *group , qb , num_block , set , col  );

   set++;
   }
  num_block++;
  }

 std::sort( dvar_to_idx.begin() , dvar_to_idx.end() );

 if( numquadrows == 0 )
  fill_columns_by_rows();

 if( numquadrows != 0 ) {
  // scan the static constraints - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  num_block = 0;
  for( auto qb : v_BFS ) {
   Index set = 0;  // counter for the constraint groups

   for( const auto & group : qb->get_static_constraint_groups() ) {
    // Call specific function to scan the new group of Constraints
    if( group )
     scan_group< FRowConstraint >( *group , qb , num_block , set , row  );

    set++;
    }
   num_block++;
   }
  std::sort( scon_to_idx.begin() , scon_to_idx.end() );
  scan_reserved_rows( row );

  // scan the dynamic constraints - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  num_block = 0;
  for( auto qb : v_BFS ) {
   Index set = 0;  // counter for the constraint groups

   for( const auto & group : qb->get_dynamic_constraint_groups() ) {
    if( group )
     scan_dynamic_group< FRowConstraint >( *group , qb , num_block , set ,
                                         row );

    set++;
    }
   num_block++;
   }

  std::sort( dcon_to_idx.begin() , dcon_to_idx.end() );
  } // end if( numquadrows != 0 )

 // scan the objective- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 objsense = 0;
 for( auto qb : v_BFS ) {
  // a Block whose Objective is to be ignored has no say on the sense
  if( is_objective_excluded( qb ) )
   continue;

  switch( qb->get_objective_sense() ) {
   case( Objective::eMax ):
    if( objsense == 1 )
     throw( std::invalid_argument(
                "MILPSolver::load_problem: mixed max/min "
                "Objective not supported" ) );
    objsense = -1; break;
   case( Objective::eMin ):
    if( objsense == -1 )
     throw( std::invalid_argument(
                "MILPSolver::load_problem: mixed max/min "
                "Objective not supported" ) );
     objsense = 1;
   }

  if( auto * obj = memo_cast< FRealObjective * >( qb->get_objective() ) ) {
   auto it = f_obj_weight.find( qb );
   scan_objective( obj , it == f_obj_weight.end() ? 1 : it->second );
   }
  }

 // unlock the Block- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 rlock.unlock();

 DEBUG_LOG( "objective   = " << log_vector( objective ) << std::endl );
 DEBUG_LOG( "q_objective = " << log_vector( q_objective ) << std::endl );
 DEBUG_LOG( "rhs         = " << log_vector( rhs ) << std::endl );
 DEBUG_LOG( "rngval      = " << log_vector( rngval ) << std::endl );
 DEBUG_LOG( "sense       = " << log_vector( sense ) << std::endl );
 DEBUG_LOG( "matbeg      = " << log_vector( matbeg ) << std::endl );
 DEBUG_LOG( "matcnt      = " << log_vector( matcnt ) << std::endl );
 DEBUG_LOG( "matind      = " << log_vector( matind ) << std::endl );
 DEBUG_LOG( "matval      = " << log_vector( matval ) << std::endl );
 DEBUG_LOG( "lb          = " << log_vector( lb ) << std::endl );
 DEBUG_LOG( "ub          = " << log_vector( ub ) << std::endl );
 DEBUG_LOG( "xctype      = " << log_vector( xctype ) << std::endl );

 if( ! objsense )  // not defined anywhere in the Block
  objsense = 1;    // take one pick (minimization)

 f_load_bound.clear();
 f_load_bounds.clear();

 v_prev_col.assign( numcols , -1 );
 if( ! old_col.empty() )
  for( int j = 0 ; j < numcols ; ++j ) {
   auto it = old_col.find( variable_with_index( j ) );
   if( it != old_col.end() )
    v_prev_col[ j ] = it->second;
   }

 v_prev_row.assign( numrows , -1 );
 if( ! old_row.empty() )
  for( int i = 0 ; i < numrows ; ++i ) {
   auto it = old_row.find( constraint_with_index( i ) );
   if( it != old_row.end() )
    v_prev_row[ i ] = it->second;
   }

 // the matrix by columns is kept up to date with the rows and the columns
 // added and removed, unless the reserved columns and rows would have to
 // follow them [see structure_tracked()]
 f_csc_track = ( numquadrows == 0 ) && ( f_rsv_cols == 0 ) &&
               ( f_rsv_rows == 0 );
 reset_pending_structure();

 }  // end( MILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

void MILPSolver::consumed_changes( void )
{
 f_changed = 0;
 v_prev_col.resize( numcols );
 std::iota( v_prev_col.begin() , v_prev_col.end() , 0 );
 v_prev_row.resize( numrows );
 std::iota( v_prev_row.begin() , v_prev_row.end() , 0 );
 prev_numcols = numcols;
 prev_numrows = numrows;
 f_prev_current = true;
 }

/*--------------------------------------------------------------------------*/

template< typename T >
 void MILPSolver::scan_group( const BaseGroup & group , Block * qb ,
			      Index num_block , Index set , Index & counter )
{
 constexpr bool is_constraint = std::is_same_v< T , FRowConstraint >;
 const Index start = counter;

 // the group gives its elements one run of contiguous ones at a time, which
 // is what the dictionaries record: inside a run the index of an element is
 // a subtraction from the first, across two runs it is not
 const bool scanned = group.for_each_run_as< T >(
  [ this , & counter ]( const T * first , Index n ) {
   if constexpr( is_constraint ) {
    scon_to_idx.emplace_back( first , counter , n );
    idx_to_scon.emplace_back( counter , first );
    for( Index i = 0 ; i < n ; ++i )
     scan_constraint( first[ i ] , counter );
    }
   else {
    svar_to_idx.emplace_back( first , counter , n );
    idx_to_svar.emplace_back( counter , first );
    for( Index i = 0 ; i < n ; ++i ) {
     scan_variable( first[ i ] , counter );
     // fill the vector linking a Variable to its bounds
     scan_static_variable_bound( first[ i ] , f_scan_bounds );
     }
    }
   } );

 if( ! scanned )
  // the group holds something else, e.g., :OneVarConstraint, which are read
  // as the bounds of their Variable and are not rows of the problem
  return;

 // the names are only given to the back-end with intUseCustomNames, and
 // are not made otherwise [see intUseCustomNames]
 if( ! use_custom_names )
  return;

 // write the names: a group of rank 0 or 1 numbers its elements in one
 // sequence, while from rank 2 on the name carries the indices of the cell,
 // followed by the position in the cell when the cell holds more than one
 const auto & base = group.get_name();

 auto write_name = [ & ]( Index position , const std::string & suffix ) {
  std::string name;
  if( base.empty() )
   name = ( is_constraint ? "cs_" : "xs_" ) + std::to_string( num_block ) +
          "_" + std::to_string( set ) + "_" + suffix;
  else
   name = base + "_" + std::to_string( num_block ) + "_" + suffix;

  auto entry = strcpy( new char[ name.length() + 1 ] , name.c_str() );
  if constexpr( is_constraint )
   rowname[ start + position ] = entry;
  else
   colname[ start + position ] = entry;
  };

 const auto rank = group.get_rank();

 if( rank < 2 ) {
  for( Index n = 0 ; n < counter - start ; ++n )
   write_name( n , std::to_string( n ) );
  return;
  }

 // the name of an element says where it sits in the grid, whose shape the
 // group hands over once for all the cells
 const auto grid = group.get_grid();

 auto indices_of = [ & grid , rank ]( Index cell ) {
  std::array< Index , BaseGroup::max_rank > index;
  grid.get_multi_index( cell , index.data() );

  std::string is = std::to_string( index[ 0 ] );
  for( unsigned char d = 1 ; d < rank ; ++d )
   is += "_" + std::to_string( index[ d ] );

  return( is );
  };

 if( group.get_layout() == BaseGroup::eContiguous ) {
  for( Index cell = 0 ; cell < counter - start ; ++cell )
   write_name( cell , indices_of( cell ) );
  return;
  }

 Index position = 0;
 group.for_each_cell_as< T >( [ & ]( Index cell , const auto & elements ) {
  const auto is = indices_of( cell );
  for( Index n = 0 ; n < elements.size() ; ++n )
   write_name( position++ , is + "_" + std::to_string( n ) );
  } );
 } // end( MILPSolver::scan_group )

/*--------------------------------------------------------------------------*/

template< typename T >
 void MILPSolver::scan_dynamic_group( const BaseGroup & group , Block * qb ,
				      Index num_block , Index set ,
				      Index & counter )
{
 constexpr bool is_constraint = std::is_same_v< T , FRowConstraint >;
 const Index start = counter;

 // a dynamic group holds its elements one by one, so each of them gets its
 // own entry of the dictionaries, and the names are one sequence
 const bool scanned = group.for_each_as< T >(
  [ this , & counter ]( const T & element ) {
   if constexpr( is_constraint )
    scan_dynamic_constraint( element , counter );
   else {
    scan_dynamic_variable( element , counter );
    scan_dynamic_variable_bound( element , f_scan_bounds );
    }
   } );

 if( ! scanned )
  // the group holds something else, e.g., :OneVarConstraint, which are the
  // bounds of their Variable and not rows of the problem
  return;

 if( ! use_custom_names )  // the names are only made for the back-end
  return;

 const auto & base = group.get_name();

 for( Index n = 0 ; n < counter - start ; ++n ) {
  std::string name;
  if( base.empty() )
   name = ( is_constraint ? "cs_" : "xv_" ) + std::to_string( num_block ) +
          "_" + std::to_string( set ) + "_" + std::to_string( n );
  else
   name = base + "_" + std::to_string( num_block ) + "_" +
          std::to_string( n );

  auto entry = strcpy( new char[ name.length() + 1 ] , name.c_str() );
  if constexpr( is_constraint )
   rowname[ start + n ] = entry;
  else
   colname[ start + n ] = entry;
  }
 } // end( MILPSolver::scan_dynamic_group )

/*--------------------------------------------------------------------------*/

double MILPSolver::get_problem_lb( const ColVariable & var ) const
{
 double b = var.get_lb();

 for( auto * i : var.active_stuff() )
  if( auto box = cast_bound( i ) ; box && ( ! box->is_relaxed() ) )
   b = std::max( b , box->get_lhs() );

 if( ! f_col_bounds.empty() ) {
  const auto it = f_col_bounds.find( & var );
  if( it != f_col_bounds.end() )
   b = std::max( b , it->second[ 0 ] );
  }

 return( b );
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::get_problem_ub( const ColVariable & var ) const
{
 double b = var.get_ub();

 for( auto * i : var.active_stuff() )
  if( auto box = cast_bound( i ) ; box && ( ! box->is_relaxed() ) )
   b = std::min( b , box->get_rhs() );

 if( ! f_col_bounds.empty() ) {
  const auto it = f_col_bounds.find( & var );
  if( it != f_col_bounds.end() )
   b = std::min( b , it->second[ 1 ] );
  }

 return( b );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::problem_columns_rows( std::vector< ColVariable * > & cols ,
				       std::vector< FRowConstraint * > & rows )
 const
{
 cols.clear();
 rows.clear();
 for( auto qb : v_BFS ) {
  for( const auto & group : qb->get_static_variable_groups() )
   if( group )
    group->for_each_as< ColVariable >( [ & cols ]( ColVariable & v ) {
      cols.push_back( & v ); } );
  for( const auto & group : qb->get_static_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( [ & rows ]( FRowConstraint & c ) {
      rows.push_back( & c ); } );
  }
 for( auto v : idx_to_dvar )
  if( v )
   cols.push_back( const_cast< ColVariable * >( v ) );
 for( auto c : idx_to_dcon )
  if( c )
   rows.push_back( const_cast< FRowConstraint * >( c ) );
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::check_kkt( void )
{
 const double NaN = std::numeric_limits< double >::quiet_NaN();
 kkt_residuals.fill( NaN );

 if( ! has_var_solution() )
  return( 0 );

 get_var_solution( nullptr );

 // the sides a multiplier may point to, and the residual of a value
 auto scale = []( double v ) {
  return( std::isfinite( v ) ? std::max( 1.0 , std::abs( v ) ) : 1.0 );
  };
 auto viol = [ & scale ]( double v , double l , double u ) {
  return( std::max( { l - v , v - u , 0.0 } ) /
	  ( v < l ? scale( l ) : scale( u ) ) );
  };

 std::vector< ColVariable * > cols;
 std::vector< FRowConstraint * > rows;
 problem_columns_rows( cols , rows );

 // primal residual - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 bool mip = false;
 std::vector< std::array< double , 2 > > bnd( cols.size() );
 double rp = 0;
 for( std::size_t j = 0 ; j < cols.size() ; ++j ) {
  const auto x = cols[ j ]->get_value();
  // the bounds of the Block, not those a back-end clips to its infinity
  bnd[ j ] = cols[ j ]->is_fixed() ? std::array< double , 2 >{ x , x }
                                   : MILPSolver::get_problem_bounds(
							      * cols[ j ] );
  rp = std::max( rp , viol( x , bnd[ j ][ 0 ] , bnd[ j ][ 1 ] ) );
  if( cols[ j ]->is_integer() && ( relax_int_vars == 0 ) ) {
   mip = true;
   rp = std::max( rp , std::abs( x - std::round( x ) ) );
   }
  }

 bool linear = true;
 std::vector< double > act( rows.size() );
 for( std::size_t i = 0 ; i < rows.size() ; ++i ) {
  auto f = rows[ i ]->get_function();
  if( ! memo_cast< LinearFunction * >( f ) )
   linear = false;
  // the activity of the row in the problem, with the constraints weights
  // [see constraints_weight()]
  if( auto lf = f_cons_weighted ? memo_cast< LinearFunction * >( f )
                                : nullptr ) {
   act[ i ] = lf->get_constant_term();
   for( const auto & [ var , a ] : lf->get_v_var() )
    act[ i ] += a * constraints_weight( var , rows[ i ] ) * var->get_value();
   }
  else {
   f->compute();
   act[ i ] = f->get_value();
   }
  // a relaxed row is a free one, which bounds nothing [see
  // read_row_sides()]
  if( ! rows[ i ]->is_relaxed() )
   rp = std::max( rp , viol( act[ i ] , rows[ i ]->get_lhs() ,
			     rows[ i ]->get_rhs() ) );
  }

 // the enforced ConeConstraint, by their violation relative to the size of
 // F x + g, since an absolute one may well be beyond the tolerance of the
 // back-end on a correct solution (e.g., t of the order of e^{a^T x + b} in
 // an exponential cone)
 std::vector< ConeConstraint * > cones;
 for( auto c : v_cone )
  if( c && ( ! c->is_relaxed() ) ) {
   cones.push_back( c );
   c->compute();
   rp = std::max( rp , double( c->rel_viol() ) );
   }

 kkt_residuals[ 0 ] = rp;

 // the dual part needs the duals and a differentiable Objective, whose
 // costs are those in the solver [see write_obj_coefs()] - - - - - - - - - -
 if( mip || ( ! linear ) || f_obj_written )
  return( rp );
 try {  // a back-end may throw when it is not asked for duals
  if( ! has_dual_solution() )
   return( rp );
  }
 catch( std::exception & ) {
  return( rp );
  }

 // the gradient of the Objective, as that of a minimization, each Function
 // with the weight of its Objective in the problem [see objective_weight()]
 const double sgn = objsense < 0 ? -1 : 1;
 std::vector< double > z( numcols , 0 );
 double fx = 0;
 for( auto qb : v_BFS ) {
  if( is_objective_excluded( qb ) )
   continue;
  auto obj = memo_cast< FRealObjective * >( qb->get_objective() );
  if( ! obj )
   continue;
  auto f = memo_cast< C05Function * >( obj->get_function() );
  if( ! f )
   return( rp );
  const double w = objective_weight( f );
  f->compute();
  fx += w * f->get_value();
  std::vector< Function::FunctionValue > g( f->get_num_active_var() );
  f->get_linearization_coefficients( g.data() );
  for( Index k = 0 ; k < g.size() ; ++k ) {
   auto j = index_of_variable(
		static_cast< const ColVariable * >( f->get_active_var( k ) ) );
   if( ( j >= 0 ) && ( j < numcols ) )
    z[ j ] += sgn * w * g[ k ];
   }
  }

 double gnorm = 0;
 for( auto gj : z )
  gnorm = std::max( gnorm , std::abs( gj ) );

 // the safe bound [see intSafeBound]: zb = g - A' pi with the multipliers
 // that point to an infinite side set to 0, and lb = f( x ) - g' x plus the
 // minimum of pi' A x on the rows, all of it as a minimization
 // not computed with an enforced ConeConstraint, whose multiplier would
 // need to be in K^* and enter the bound with its d^T g
 const bool bound_it = safe_bound && cones.empty();
 std::vector< double > zb;
 double lb = 0;
 if( bound_it ) {
  zb = z;
  lb = sgn * fx;
  for( std::size_t j = 0 ; j < cols.size() ; ++j ) {
   auto jj = index_of_variable( cols[ j ] );
   if( ( jj >= 0 ) && ( jj < numcols ) )
    lb -= z[ jj ] * cols[ j ]->get_value();
   }
  }

 // only the multipliers of the rows are read here, z being computed out of
 // them: reduced costs that do not fit the OneVarConstraint of the Block
 // (one pointing to a bound in the solver only, say) make
 // write_dual_solution() throw after it has written those multipliers
 f_rows_dual_written = false;
 try {
  get_dual_solution( nullptr );
  }
 catch( std::exception & ) {
  if( ! f_rows_dual_written ) {  // the duals do not even fit the Block
   kkt_residuals[ 1 ] = Inf< double >();
   return( Inf< double >() );
   }
  }

 // the multipliers of the rows, and z = g - A' pi - - - - - - - - - - - - - -
 double rd = 0;
 double gap = 0;
 for( std::size_t i = 0 ; i < rows.size() ; ++i ) {
  const double pi = - sgn * rows[ i ]->get_dual();
  if( pi == 0 )
   continue;
  // the sides of a relaxed row are infinite, as in the back-end
  const bool relaxed = rows[ i ]->is_relaxed();
  const double lhs = relaxed ? - Inf< double >() : rows[ i ]->get_lhs();
  const double rhs = relaxed ? Inf< double >() : rows[ i ]->get_rhs();
  const double side = pi > 0 ? lhs : rhs;
  if( std::isfinite( side ) )
   gap += std::abs( pi * ( act[ i ] - side ) );
  else
   rd = std::max( rd , std::abs( pi ) );
  auto lf = static_cast< LinearFunction * >( rows[ i ]->get_function() );
  const bool bounded = bound_it && std::isfinite( side );
  if( bounded ) {  // the side is that of the activity, constant included,
   // and so are the terms in Variable that are not columns
   double out = 0;
   if( const auto it = f_out_shift.find( rows[ i ] ) ;
       it != f_out_shift.end() )
    out = it->second;
   lb += pi * ( side - lf->get_constant_term() - out );
   }
  for( const auto & [ var , a ] : lf->get_v_var() ) {
   auto j = index_of_variable( var );
   if( ( j >= 0 ) && ( j < numcols ) ) {
    const double d = pi * a * constraints_weight( var , rows[ i ] );
    z[ j ] -= d;
    if( bounded )
     zb[ j ] -= d;
    }
   }
  }

 // the multipliers of the ConeConstraint, a = - sgn d in K^* as pi is for
 // a row [see VectorConeConstraint::set_dual()], with a^T ( F x + g ) in
 // the gap; whether a is in K^* is not checked
 for( auto c : cones ) {
  auto vc = memo_cast< const VectorConeConstraint * >( c );
  if( ( ! vc ) || vc->get_dual().empty() )
   continue;
  const auto & d = vc->get_dual();
  const auto & vars = c->get_variables();
  std::vector< double > y( c->get_constant_term() );
  y.resize( c->get_dimension() , 0 );
  for( const auto & t : c->get_terms() ) {
   y[ t.row ] += t.coeff * vars[ t.var ]->get_value();
   auto j = index_of_variable( vars[ t.var ] );
   if( ( j >= 0 ) && ( j < numcols ) )
    z[ j ] += sgn * d[ t.row ] * t.coeff;
   }
  double ay = 0;
  for( Index i = 0 ; i < y.size() ; ++i )
   ay -= sgn * d[ i ] * y[ i ];
  gap += std::abs( ay );
  }

 // the multipliers of the bounds
 for( std::size_t j = 0 ; j < cols.size() ; ++j ) {
  auto jj = index_of_variable( cols[ j ] );
  if( ( jj < 0 ) || ( jj >= numcols ) || ( z[ jj ] == 0 ) )
   continue;
  const double bound = z[ jj ] > 0 ? bnd[ j ][ 0 ] : bnd[ j ][ 1 ];
  if( std::isfinite( bound ) )
   gap += std::abs( z[ jj ] * ( cols[ j ]->get_value() - bound ) );
  else
   rd = std::max( rd , std::abs( z[ jj ] ) );
  }

 kkt_residuals[ 1 ] = rd / std::max( 1.0 , gnorm );
 kkt_residuals[ 2 ] = gap / scale( fx );

 if( bound_it ) {
  for( std::size_t j = 0 ; ( j < cols.size() ) && ( lb > - Inf< double >() ) ;
       ++j ) {
   auto jj = index_of_variable( cols[ j ] );
   if( ( jj < 0 ) || ( jj >= numcols ) || ( zb[ jj ] == 0 ) )
    continue;
   const double bound = zb[ jj ] > 0 ? bnd[ j ][ 0 ] : bnd[ j ][ 1 ];
   lb = std::isfinite( bound ) ? lb + zb[ jj ] * bound : - Inf< double >();
   }
  f_safe_bound = sgn * lb;
  }

 return( std::max( { kkt_residuals[ 0 ] , kkt_residuals[ 1 ] ,
		     kkt_residuals[ 2 ] } ) );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::can_create_threads( int n )
{
 // the fewest threads that could not live together: as many or more are
 // not tried again, which would create and join them at every solve
 static std::atomic< int > failed = std::numeric_limits< int >::max();
 if( n >= failed.load( std::memory_order_relaxed ) )
  return( false );

 std::vector< std::thread > made;
 made.reserve( std::max( n , 1 ) );
 std::mutex hold;  // all of them live together, as in a pool
 bool ok = true;
 {
  std::lock_guard< std::mutex > held( hold );
  try {
   for( int i = 1 ; i < n ; ++i )
    made.emplace_back( [ & hold ] {
			 // the memory of its own that a thread takes when
			 // it first allocates, as those of a pool do
			 void * volatile p = std::malloc( 1 );
			 std::free( p );
			 std::lock_guard< std::mutex > h( hold ); } );
   }
  catch( const std::system_error & ) {
   ok = false;
   }
  }
 for( auto & t : made )
  t.join();

 if( ! ok )
  for( int f = failed.load() ; ( n < f ) &&
	 ( ! failed.compare_exchange_weak( f , n ) ) ; );

 return( ok );

 }  // end( MILPSolver::can_create_threads )

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPSolver::block_bounds( const ColVariable & var )
 const
{
 std::array< double , 2 > ret;
 ret[ 0 ] = var.get_lb();
 ret[ 1 ] = var.get_ub();

 for( auto * i : var.active_stuff() )
  if( auto box = cast_bound( i ) ; box && ( ! box->is_relaxed() ) ) {
   ret[ 0 ] = std::max( ret[ 0 ] , box->get_lhs() );
   ret[ 1 ] = std::min( ret[ 1 ] , box->get_rhs() );
   }

 return( ret );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPSolver::block_bounds( const ColVariable & var ,
		    const std::vector< OneVarConstraint * > & bounds ) const
{
 std::array< double , 2 > ret;
 ret[ 0 ] = var.get_lb();
 ret[ 1 ] = var.get_ub();

 for( auto * box : bounds )
  if( ! box->is_relaxed() ) {
   ret[ 0 ] = std::max( ret[ 0 ] , box->get_lhs() );
   ret[ 1 ] = std::min( ret[ 1 ] , box->get_rhs() );
   }

 return( ret );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::solver_bounds( const ColVariable & var ,
				std::array< double , 2 > & bd ) const
{
 if( f_col_bounds.empty() )
  return;

 const auto it = f_col_bounds.find( & var );
 if( it != f_col_bounds.end() ) {
  bd[ 0 ] = std::max( bd[ 0 ] , it->second[ 0 ] );
  bd[ 1 ] = std::min( bd[ 1 ] , it->second[ 1 ] );
  }
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPSolver::get_problem_bounds(
					      const ColVariable & var ) const
{
 auto ret = block_bounds( var );
 solver_bounds( var , ret );
 return( ret );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::get_active_constraints(
                         const ColVariable & var ,
                         std::vector< FRowConstraint * > & active_constraints )
 const
{
 active_constraints.clear();
 for( auto * i : var.active_stuff() )
  if( auto * row = cast_active< FRowConstraint >( i ) )
    if( is_mine( row->get_Block() ) )
     active_constraints.push_back( row );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::get_active_bounds( const ColVariable & var ,
                     std::vector< OneVarConstraint * > & active_bounds ) const
{
 active_bounds.clear();
 for( auto * i : var.active_stuff() )
  if( auto row = cast_bound( i ) )
   active_bounds.push_back( row );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR PROBLEM DESCRIPTION ---------------------*/
/*--------------------------------------------------------------------------*/

int MILPSolver::index_of_variable( const ColVariable * var ) const
{
 auto i = index_of_static_variable( var );
 return( i < Inf< int >() ? i : index_of_dynamic_variable( var ) );
 }

/*--------------------------------------------------------------------------*/

/// the position of \p var in the run of \p n ColVariable from \p first,
/// or -1: the addresses are compared, as \p var may be of no run at all
static int position_in_run( const ColVariable * first , int n ,
                            const ColVariable * var )
{
 const auto a = reinterpret_cast< std::uintptr_t >( first );
 const auto v = reinterpret_cast< std::uintptr_t >( var );
 if( ( v < a ) || ( v - a >= std::uintptr_t( n ) * sizeof( ColVariable ) ) )
  return( -1 );
 return( int( ( v - a ) / sizeof( ColVariable ) ) );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::index_of_variable( const ColVariable * var ,
                                   ColumnHint & hint ) const
{
 // the runs of static columns in the order of the columns, the r-th from
 // the column idx_to_svar[ r ].first on, up to that of the next one
 const auto in_run = [ this , var ]( std::size_t r ) {
  const int start = idx_to_svar[ r ].first;
  const int end = ( r + 1 < idx_to_svar.size() ) ? idx_to_svar[ r + 1 ].first
                                                 : static_vars;
  const int d = position_in_run( idx_to_svar[ r ].second , end - start ,
                                 var );
  return( d < 0 ? -1 : start + d );
  };

 // the run of the last static column found, and the next one
 if( hint.run < idx_to_svar.size() )
  for( auto r = hint.run ; ( r <= hint.run + 1 ) &&
                           ( r < idx_to_svar.size() ) ; ++r )
   if( const int j = in_run( r ) ; j >= 0 ) {
    hint.run = r;
    return( j );
    }

 // the dynamic column after the last one found, and that one
 if( hint.col >= static_vars )
  for( int c = hint.col + 1 ; c >= hint.col ; --c )
   if( ( c - static_vars < int( idx_to_dvar.size() ) ) &&
       ( idx_to_dvar[ c - static_vars ] == var ) ) {
    hint.col = c;
    return( c );
    }

 if( const int j = index_of_static_variable( var ) ; j < Inf< int >() ) {
  // the run of j, the last one that does not start after it
  hint.run = std::size_t( std::upper_bound( idx_to_svar.begin() ,
                                            idx_to_svar.end() ,
                                            std::make_pair( j , nullptr ) ,
                                            []( auto & p1 , auto & p2 ) {
                                             return( p1.first < p2.first );
                                             } ) -
                          idx_to_svar.begin() ) - 1;
  return( j );
  }

 const int j = index_of_dynamic_variable( var );
 if( j < Inf< int >() )
  hint.col = j;
 return( j );
 }

/*--------------------------------------------------------------------------*/

std::size_t MILPSolver::static_run( const ColVariable * var ) const
{
 constexpr auto none = std::numeric_limits< std::size_t >::max();
 if( svar_to_idx.empty() )
  return( none );

 #ifdef MILPSolver_DEBUG
  assert( std::is_sorted( svar_to_idx.begin() , svar_to_idx.end() ) );
 #endif
 auto it = upper_bound( svar_to_idx.begin() , svar_to_idx.end(),
                        std::make_tuple( var , 0 , 0 ) ,
                        [ & ]( auto & p1 , auto & p2 ) {
                         return( std::get< 0 >( p1 ) < std::get< 0 >( p2 ) );
                        } );

 // Now it refers to the first (group of) element(s) greater than var
 if( it == svar_to_idx.begin() )
  return( none );

 --it;

 // the element belongs to this group if its address is in it
 if( position_in_run( std::get< 0 >( *it ) , std::get< 2 >( *it ) , var )
     >= 0 )
  return( std::size_t( it - svar_to_idx.begin() ) );

 // The element doesn't exist
 return( none );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::index_of_static_variable( const ColVariable * var ) const
{
 const auto r = static_run( var );
 if( r >= svar_to_idx.size() )
  return( Inf< int >() );

 const auto & [ first , start , n ] = svar_to_idx[ r ];
 return( start + position_in_run( first , n , var ) );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::index_of_dynamic_variable( const ColVariable * var ) const
{
 #ifdef MILPSolver_DEBUG
  assert( std::is_sorted( dvar_to_idx.begin() , dvar_to_idx.end() ) );
 #endif
 auto it = lower_bound( dvar_to_idx.begin() , dvar_to_idx.end(),
                        std::make_pair( var , 0 ) ,
                        [ & ]( auto & p1 , auto & p2 ) {
                         return( p1.first < p2.first );
                        } );

 if( ( it != dvar_to_idx.end() ) && ( it->first == var ) )
  return( it->second );

 return( Inf< int >() );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::index_of_constraint( const FRowConstraint * con ) const
{
 auto i = index_of_static_constraint( con );
 return( i < Inf< int >() ? i : index_of_dynamic_constraint( con ) );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::index_of_static_constraint( const FRowConstraint * con ) const
{
 if( scon_to_idx.empty() )
  return( Inf< int >() );

 #ifdef MILPSolver_DEBUG
  assert( std::is_sorted( scon_to_idx.begin(), scon_to_idx.end() ) );
 #endif
 auto it = upper_bound( scon_to_idx.begin() , scon_to_idx.end() ,
                        std::make_tuple( con , 0 , 0 , false ) ,
                        [ & ]( auto & p1 , auto & p2 ) {
                         return( std::get< 0 >( p1 ) < std::get< 0 >( p2 ) );
                        } );

 // Now it refers to the first (group of) element(s) greater than var
 if( it == scon_to_idx.begin() )
  return( Inf< int >() );

 --it;

 // First element of the constraint group
 auto first = const_cast< const FRowConstraint * >( std::get< 0 >( *it ) );
 int distance = std::distance( first , con );

 if( ( distance >= 0 ) && ( distance < std::get< 2 >( *it ) ) )
  // The element belongs to this group
  return( std::get< 1 >( *it ) + distance );

 // The element doesn't exist
 return( Inf< int >() );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::index_of_dynamic_constraint( const FRowConstraint * con )
 const {
 #ifdef MILPSolver_DEBUG
  assert( std::is_sorted( dcon_to_idx.begin() , dcon_to_idx.end() ) );
 #endif
 auto it = lower_bound( dcon_to_idx.begin() , dcon_to_idx.end() ,
                        std::make_pair( con , 0 ),
                        [ & ]( auto & p1 , auto & p2 ) {
                         return( p1.first < p2.first );
                        } );

 if( ( it != dcon_to_idx.end() ) && ( it->first == con ) )
  return( it->second );

 return( Inf< int >() );
 }

/*--------------------------------------------------------------------------*/

const ColVariable * MILPSolver::variable_with_index( int i ) const
{
 if( i < static_vars )
  return( static_variable_with_index( i ) );

 return( dynamic_variable_with_index( i ) );
 }

/*--------------------------------------------------------------------------*/

const ColVariable * MILPSolver::static_variable_with_index( int i ) const
{
 if( ( i < 0 ) || ( i >= static_vars ) || idx_to_svar.empty() )
  return( nullptr );

 #ifdef MILPSolver_DEBUG
  assert( std::is_sorted( idx_to_svar.begin(), idx_to_svar.end() ) );
 #endif
 auto it = upper_bound( idx_to_svar.begin(), idx_to_svar.end(),
                        std::make_pair( i, nullptr ),
                        [ & ]( auto & p1, auto & p2 ) {
                         return( p1.first < p2.first );
                        } );

 // Now it refers to the first (group of) element(s) greater than i
 if( it == idx_to_svar.begin() )
  return( nullptr );

 --it;

 int distance = i - it->first;
 return( it->second + distance );
 }

/*--------------------------------------------------------------------------*/

const ColVariable * MILPSolver::dynamic_variable_with_index( int i ) const
{
 const int k = i - static_vars;
 if( ( k >= 0 ) && ( k < int( idx_to_dvar.size() ) ) )
  return( idx_to_dvar[ k ] );

 return( nullptr );
 }

/*--------------------------------------------------------------------------*/

const FRowConstraint * MILPSolver::constraint_with_index( int i ) const
{
 if( i < static_cons )
  return( static_constraint_with_index( i ) );

 return( dynamic_constraint_with_index( i ) );
 }

/*--------------------------------------------------------------------------*/

const FRowConstraint * MILPSolver::static_constraint_with_index( int i )
 const {
 if( ( i < 0 ) || ( i >= static_cons ) || idx_to_scon.empty() )
  return( nullptr );

 #ifdef MILPSolver_DEBUG
  assert( std::is_sorted( idx_to_scon.begin() , idx_to_scon.end() ) );
 #endif
 auto it = upper_bound( idx_to_scon.begin() , idx_to_scon.end() ,
                        std::make_pair( i , nullptr ) ,
                        [ & ]( auto & p1 , auto & p2 ) {
                         return( p1.first < p2.first );
                        } );

 // Now it refers to the first (group of) element(s) greater than i
 if( it == idx_to_scon.begin() )
  return( nullptr );

 --it;

 int distance = i - it->first;
 return( it->second + distance );
 }

/*--------------------------------------------------------------------------*/

const FRowConstraint * MILPSolver::dynamic_constraint_with_index( int i )
 const {
 const int k = i - static_cons;
 if( ( k >= 0 ) && ( k < int( idx_to_dcon.size() ) ) )
  return( idx_to_dcon[ k ] );

 return( nullptr );
 }

/*--------------------------------------------------------------------------*/
/*------------- AUXILIARY METHODS FOR POPULATING THE PROBLEM  --------------*/
/*--------------------------------------------------------------------------*/

void MILPSolver::scan_dynamic_variable( const ColVariable & var ,
					Index & col )
{
 dvar_to_idx.emplace_back( & var , col );
 idx_to_dvar.emplace_back( & var );
 scan_variable( var , col );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_variable( const ColVariable & var , Index & col )
{
 // Check if the Variable is not empty
 if( var.get_Block() == nullptr )
  throw( std::invalid_argument(
             "MILPSolver::scan_variable: the provided variable is empty" ) );

 // the bounds of the column, out of those read from the groups at the
 // load [see f_load_bound]: the active stuff is only looked at for a
 // column with more than one, whose order it gives
 f_scan_bounds.clear();
 if( ! f_load_bound.empty() )
  if( auto it = f_load_bound.find( & var ) ; it != f_load_bound.end() ) {
   if( f_load_bounds.empty() || ( ! f_load_bounds.count( & var ) ) )
    f_scan_bounds.push_back( it->second );
   else
    get_active_bounds( var , f_scan_bounds );
   }

 read_column_bounds( var , col , f_scan_bounds );

 if( var.is_integer() && ( ! relax_int_vars ) ) {
  ++int_vars;
  if( var.is_unitary() && var.is_positive() )
   xctype[ col ] = 'B'; // Binary
  else
   xctype[ col ] = 'I'; // Integer
  }
 else
  xctype[ col ] = 'C';  // Continuous

 // without quadratic rows, the entries of the column are counted and
 // written by fill_columns_by_rows(), once all the columns are known
 ++col;
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::fill_columns_by_rows( void )
{
 // the rows are read in the order of their index, twice: the first time
 // to count the entries of each column, the second to write them, so the
 // entries of each column come sorted by row, as the solvers expect, and
 // the occurrences of a variable in the same row are consecutive and summed
 // into one entry (some back-ends reject a repeated row in a column); the
 // cost is that of reading the matrix twice, the column of each term being
 // looked up once [see index_of_variable( var , hint )]
 std::vector< int > tcol;  // the column of each term of the rows, in order
 std::vector< int > last( numcols , -1 );  // the last row of each column
 matcnt.assign( numcols , 0 );

 ColumnHint hint;
 for( int i = 0 ; i < numrows ; ++i ) {
  auto con = constraint_with_index( i );
  if( ! con )
   continue;
  auto f = con->get_function();
  auto lf = memo_cast< const LinearFunction * >( f );
  if( ! lf ) {
   // a row that is not linear has no entries here, hence none of its
   // Variable can be a column
   if( f )
    for( Index k = 0 ; k < f->get_num_active_var() ; ++k )
     if( auto v = memo_cast< const ColVariable * >( f->get_active_var( k ) ) ;
         v && ( index_of_variable( v , hint ) < Inf< int >() ) )
      throw( std::logic_error( "MILPSolver::fill_columns_by_rows: a column "
                               "is active in a row that is not in the "
                               "problem" ) );
   continue;
   }

  for( const auto & el : lf->get_v_var() ) {
   const int j = index_of_variable( el.first , hint );
   tcol.push_back( j );
   if( ( j < Inf< int >() ) && ( last[ j ] != i ) ) {
    last[ j ] = i;
    ++matcnt[ j ];
    }
   }
  }

 matbeg.resize( numcols + 1 );
 matbeg[ 0 ] = 0;
 for( int j = 0 ; j < numcols ; ++j )
  matbeg[ j + 1 ] = matbeg[ j ] + matcnt[ j ];
 matind.assign( matbeg[ numcols ] , 0 );
 matval.assign( matbeg[ numcols ] , 0 );

 std::vector< int > filled( numcols , 0 );
 auto t = tcol.begin();

 for( int i = 0 ; i < numrows ; ++i ) {
  auto con = constraint_with_index( i );
  if( ! con )
   continue;
  auto lf = memo_cast< const LinearFunction * >( con->get_function() );
  if( ! lf )
   continue;

  for( const auto & [ v , coeff ] : lf->get_v_var() ) {
   const int j = *(t++);
   if( j == Inf< int >() ) {  // not a column: a constant at its value
    f_out_shift[ con ] += coeff * constraints_weight( v , con ) *
                          v->get_value();
    f_out_vars.emplace_back( v , v->get_value() );
    f_out_fun.insert( lf );
    continue;
    }

   const double val = coeff * constraints_weight( v , con );
   const auto pos = matbeg[ j ] + filled[ j ];
   if( filled[ j ] && ( matind[ pos - 1 ] == i ) )
    matval[ pos - 1 ] += val;
   else {
    matind[ pos ] = i;
    matval[ pos ] = val;
    ++filled[ j ];
    }
   }
  }

 // the sides, read before the terms in Variable that are not columns were
 // known, are read again with them [see read_row_sides()]
 for( const auto & el : f_out_shift )
  read_row_sides( *el.first , index_of_constraint( el.first ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_dynamic_constraint( const FRowConstraint & con ,
					  Index & row )
{
 dcon_to_idx.emplace_back( & con , row );
 idx_to_dcon.emplace_back( & con );

 scan_constraint( con , row );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_constraint( const FRowConstraint & con , Index & row  )
{
 // Check if the Constraint is not empty
 if( con.get_Block() == nullptr )
  throw( std::invalid_argument(
             "MILPSolver::scan_constraint: "
             "the provided constraint is empty" ) );

 /* We have to check wheter we have quadratic constraints in the model or not.
  * If the model is QP, then matbeg, matcnt, ... store the matrix coefficients
  * grouped by rows. */
 if( numquadrows != 0 ) {
  if( auto f = con.get_function() ) {

   // a constraints weight [see constraints_weight()] has a meaning in a
   // Constraint separable by Block only, which a quadratic one is not
   if( f_cons_weighted && ( ! memo_cast< const LinearFunction * >( f ) ) )
    for( Index k = 0 ; k < f->get_num_active_var() ; ++k )
     if( constraints_weight( f->get_active_var( k ) , & con ) != 1 )
      throw( std::invalid_argument( "MILPSolver::scan_constraint: a "
       "constraints weight [see Block::set_constraints_weight()] in a "
       "quadratic Constraint, which is not separable by Block, is not "
       "supported" ) );

   /* If the DEBUG is activated, we can check wether a variable appears
   * multiple times in a single constraint, which will clearly produce
   * an error in later stage of the process. */
   #ifdef MILPSolver_DEBUG
    // Initialize vector to store active variables indices
    std::vector< int > idxs_av;
   #endif

    if( row == 0 )
      matbeg[ row ] = 0;
    else
      matbeg[ row ] = matbeg[ row - 1 ] + matcnt[ row - 1 ];

    if( auto lf = memo_cast< const LinearFunction * >( f ) ) {
      int j = 0;

      for( auto el : lf->get_v_var() ) {
        auto * v = memo_cast< ColVariable * >( std::get< 0 >( el ) );
        auto idx_v = index_of_variable( v );

        if( idx_v == Inf< int >() ) {  // not a column: a constant
         f_out_shift[ & con ] += std::get< 1 >( el ) *
                                 constraints_weight( v , & con ) *
                                 v->get_value();
         f_out_vars.emplace_back( v , v->get_value() );
         f_out_fun.insert( lf );
         continue;
         }

        matval[ matbeg[ row ] + j ] =
         std::get< 1 >( el ) * constraints_weight( v , & con );
        matind[ matbeg[ row ] + j ] = idx_v;

        #ifdef MILPSolver_DEBUG
          // Add the variable index to the safety vector
          idxs_av.push_back( idx_v );
        #endif

        j++;
      }
      matcnt[ row ] = j;
    }
    else if( is_quad_function( f ) ) {
      // the linear part goes in the matrix, the quadratic one in q_part
      std::vector< int > lind;
      std::vector< double > lval;
      read_quad_row( con , lind , lval , q_part[ row ] );
      matcnt[ row ] = lind.size();
      for( std::size_t k = 0 ; k < lind.size() ; ++k ) {
        matval[ matbeg[ row ] + k ] = lval[ k ];
        matind[ matbeg[ row ] + k ] = lind[ k ];

        #ifdef MILPSolver_DEBUG
          // Add the variable index to the safety vector
          idxs_av.push_back( lind[ k ] );
        #endif
      }
    }
    else
      throw( std::invalid_argument(
                  "MILPSolver::scan_constraint: "
                  "unexpected constraint type" ) );

    #ifdef MILPSolver_DEBUG
      // Now perform the actual sanity check of not having repeated variables
      // in the constraint

      // Sort the vector with respect to the variable indices
      std::sort( idxs_av.begin(), idxs_av.end() );

      // Now check there are no repeated indices
      if( idxs_av.size() > 0 ){
        for( int j = 0 ; j < idxs_av.size() - 1 ; ++j ){
          if( idxs_av[ j ] == idxs_av[ j + 1 ] ){
            // Error message
            std::string msg = std::string("MILPSolver Error [")
              + __func__ + "]: Variable with index " +
              std::to_string( idxs_av[ j ] ) +
              + " repeated multiple times in constraint with index " +
              std::to_string( row ) + ".\n";

            // Print warning message in MILPSolver DEBUG
            DEBUG_LOG( msg.c_str() );
          }
        }
      }
    #endif
   }
  }

 read_row_sides( con , row );
 ++row;
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::write_col_bounds( const ColVariable & var )
{
 if( lb.empty() || ( ! can_write_col_bounds() ) )
  return( false );
 const int j = index_of_variable( & var );
 if( ( j < 0 ) || ( j >= numcols ) )
  return( false );
 read_column_bounds( var , j );
 f_changed |= kBounds;
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::write_obj_coefs( const std::vector< double > & obj )
{
 if( ( int( obj.size() ) != numcols ) || ( ! can_write_obj_coefs() ) )
  return( false );
 set_linear_objective( obj );
 f_bounds_only = false;  // the last basis is no longer dual feasible
 f_obj_written = true;
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::give_back_obj_coefs( const std::vector< double > & obj )
{
 if( ! write_obj_coefs( obj ) )
  return( false );
 f_obj_written = false;
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::write_reserved_coefs( const std::vector< int > & rows ,
				       const std::vector< int > & cols ,
				       const std::vector< double > & vals )
{
 if( ( rows.size() != cols.size() ) || ( rows.size() != vals.size() ) )
  return( false );
 for( std::size_t k = 0 ; k < rows.size() ; ++k )
  if( ( ! is_reserved_row( rows[ k ] ) ) || ( cols[ k ] < 0 ) ||
      ( cols[ k ] >= numcols ) )
   return( false );
 if( rows.empty() )
  return( true );
 set_reserved_coefs( rows , cols , vals );
 f_bounds_only = false;  // certify_bounds() does not see them
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::write_reserved_rhs( const std::vector< int > & rows ,
				     const std::vector< double > & rhs )
{
 if( rows.size() != rhs.size() )
  return( false );
 for( auto i : rows )
  if( ! is_reserved_row( i ) )
   return( false );
 if( rows.empty() )
  return( true );
 set_reserved_rhs( rows , rhs );
 f_bounds_only = false;  // certify_bounds() does not see them
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::write_reserved_col_bounds( const std::vector< int > & cols ,
					    const std::vector< double > & lb ,
					    const std::vector< double > & ub )
{
 if( ( cols.size() != lb.size() ) || ( cols.size() != ub.size() ) )
  return( false );
 for( auto j : cols )
  if( ! is_reserved_col( j ) )
   return( false );
 if( cols.empty() )
  return( true );
 set_reserved_col_bounds( cols , lb , ub );
 f_bounds_only = false;  // certify_bounds() does not see them
 return( true );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::set_reserved_coefs( const std::vector< int > & rows ,
				     const std::vector< int > & cols ,
				     const std::vector< double > & vals )
{
 throw( std::logic_error( "MILPSolver::set_reserved_coefs: the back-end "
			  "cannot write the reserved rows" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::set_reserved_rhs( const std::vector< int > & rows ,
				   const std::vector< double > & rhs )
{
 throw( std::logic_error( "MILPSolver::set_reserved_rhs: the back-end cannot "
			  "write the reserved rows" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::set_reserved_col_bounds( const std::vector< int > & cols ,
					  const std::vector< double > & lb ,
					  const std::vector< double > & ub )
{
 throw( std::logic_error( "MILPSolver::set_reserved_col_bounds: the back-end "
			  "cannot write the reserved columns" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::get_col_bounds( MILPSolverState & st ) const
{
 st.bnd_col.clear();
 st.bnd_lb.clear();
 st.bnd_ub.clear();
 for( const auto & [ var , bd ] : f_col_bounds ) {
  const int j = index_of_variable( var );
  if( ( j < 0 ) || ( j >= numcols ) )
   continue;
  st.bnd_col.push_back( j );
  st.bnd_lb.push_back( bd[ 0 ] );
  st.bnd_ub.push_back( bd[ 1 ] );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::put_col_bounds( const MILPSolverState & st )
{
 if( f_col_bounds.empty() && st.bnd_col.empty() )
  return;

 // the columns that lose their bounds or change them, then the new ones
 const auto old = std::move( f_col_bounds );
 f_col_bounds.clear();
 for( std::size_t k = 0 ; k < st.bnd_col.size() ; ++k )
  if( auto var = variable_with_index( st.bnd_col[ k ] ) )
   f_col_bounds[ var ] = { st.bnd_lb[ k ] , st.bnd_ub[ k ] };
 for( const auto & [ var , bd ] : old ) {
  const auto it = f_col_bounds.find( var );
  if( ( it == f_col_bounds.end() ) || ( it->second != bd ) )
   write_col_bounds( *var );
  }
 for( const auto & [ var , bd ] : f_col_bounds )
  if( ! old.contains( var ) )
   write_col_bounds( *var );
 }

/*--------------------------------------------------------------------------*/

State * MILPSolver::get_State( void ) const
{
 if( f_col_bounds.empty() )
  return( nullptr );

 auto st = new MILPSolverState();
 st->solver = classname();
 get_col_bounds( *st );
 return( st );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::put_State( const State & state )
{
 auto st = dynamic_cast< const MILPSolverState * >( & state );
 if( st && ( st->solver == classname() ) )
  put_col_bounds( *st );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::read_column_bounds( const ColVariable & var , int col )
{
 auto bd = MILPSolver::get_problem_bounds( var );
 fix_bounds( var , bd );
 lb[ col ] = bd[ 0 ];
 ub[ col ] = bd[ 1 ];
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::read_column_bounds( const ColVariable & var , int col ,
                       const std::vector< OneVarConstraint * > & bounds )
{
 auto bd = block_bounds( var , bounds );
 solver_bounds( var , bd );
 fix_bounds( var , bd );
 lb[ col ] = bd[ 0 ];
 ub[ col ] = bd[ 1 ];
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::row_bounds( const FRowConstraint & con , double & lo ,
			     double & hi )
{
 // a relaxed constraint is free, and LHS <= function <= RHS with LHS >= RHS
 // is function = RHS [see track_inverted_row()]
 lo = con.get_lhs();
 hi = con.get_rhs();
 if( con.is_relaxed() ) {
  lo = - Inf< double >();
  hi = Inf< double >();
  }
 else
  if( lo >= hi )
   lo = hi;
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::read_row_sides( const FRowConstraint & con , int row )
{
 // the sides become sense, rhs and the range of the row: L for
 // -inf <= function <= RHS, G for LHS <= function <= inf, E for
 // LHS = RHS and R, with range = RHS - LHS, for the others
 double lo , hi;
 row_bounds( con , lo , hi );
 rngval[ row ] = 0;
 track_inverted_row( & con );

 if( lo == hi ) {
  sense[ row ] = 'E';
  rhs[ row ] = hi;
  }
 else
  if( lo == -Inf< double >() ) {
   sense[ row ] = 'L';
   rhs[ row ] = hi;
   }
  else
   if( hi == Inf< double >() ) {
    sense[ row ] = 'G';
    rhs[ row ] = lo;
    }
   else {
    sense[ row ] = 'R';
    rhs[ row ] = lo;
    rngval[ row ] = hi - lo;
    }

 // the terms in Variable that are not columns are constants, which move
 // both sides (an infinite one stays such)
 if( ! f_out_shift.empty() )
  if( const auto it = f_out_shift.find( & con ) ; it != f_out_shift.end() )
   rhs[ row ] -= it->second;
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::is_quad_function( const Function * f )
{
 // a QuadFunction is a DQuadFunction too
 return( f && ( ! memo_cast< const LinearFunction * >( f ) ) &&
         memo_cast< const DQuadFunction * >( f ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::read_quad_row( const FRowConstraint & con ,
                                std::vector< int > & lind ,
                                std::vector< double > & lval ,
                                std::map< mat_indices , double > & q )
{
 lind.clear();
 lval.clear();
 q.clear();

 // the linear coefficients that are nonzero and the diagonal of Q, which
 // QuadFunction keeps apart from the off-diagonal part
 auto diag = [ & ]( const auto & v_var , std::vector< int > & glob ) {
  for( const auto & el : v_var ) {
   const int j = index_of_variable(
                   memo_cast< const ColVariable * >( std::get< 0 >( el ) ) );
   if( j == Inf< int >() )
    refuse( "MILPSolver::read_quad_row: a quadratic row in a Variable that "
            "is not a column of the problem is not supported" );
   glob.push_back( j );
   if( std::get< 1 >( el ) != 0 ) {
    lind.push_back( j );
    lval.push_back( std::get< 1 >( el ) );
    }
   if( std::get< 2 >( el ) != 0 )
    q[ { j , j } ] = std::get< 2 >( el );
   }
  };

 // a QuadFunction is a DQuadFunction too, with the off-diagonal part
 std::vector< int > glob;
 auto qf = memo_cast< const QuadFunction * >( con.get_function() );
 if( ! qf ) {
  auto dqf = memo_cast< const DQuadFunction * >( con.get_function() );
  if( ! dqf )
   throw( std::invalid_argument( "MILPSolver::read_quad_row: the Function "
                                 "is neither DQuadFunction nor "
                                 "QuadFunction" ) );
  diag( dqf->get_v_var() , glob );
  return;
  }

 glob.reserve( qf->get_num_active_var() );
 diag( qf->get_v_var() , glob );

 // the off-diagonal part, from the local indices to those of the problem
 const auto & local = qf->get_matrix();
 for( int k = 0 ; k < local.outerSize() ; ++k )
  for( Qmat::InnerIterator it( local , k ) ; it ; ++it )
   q[ { glob[ it.row() ] , glob[ it.col() ] } ] = it.value();
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_static_variable_bound( const ColVariable & var ,
                       const std::vector< OneVarConstraint * > & bounds )
{
 // with the parameter single_bound set to true, at most one OneVarConstraint
 // can be contained in the vector
 if( single_bound && ( bounds.size() > 1 ) )
   throw( std::logic_error(
              "MILPSolver::scan_static_variable_bound: only a single "
              "OneVarConstraint can be associated to a variable when "
              "the option intSingleBound is set to 1" ) );

 svar_to_bound.push_back( nullptr );
 set_column_bounds( svar_to_bound.back() , var , bounds );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_dynamic_variable_bound( const ColVariable & var )
{
 get_active_bounds( var , f_scan_bounds );
 scan_dynamic_variable_bound( var , f_scan_bounds );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_dynamic_variable_bound( const ColVariable & var ,
                       const std::vector< OneVarConstraint * > & bounds )
{
 // with the parameter single_bound set to true, at most one OneVarConstraint
 // can be contained in the vector
 if( single_bound && ( bounds.size() > 1 ) )
   throw( std::logic_error(
              "MILPSolver::scan_dynamic_variable_bound: only a single "
              "OneVarConstraint can be associated to a variable when "
              "the option intSingleBound is set to 1" ) );

 dvar_to_bound.push_back( nullptr );
 set_column_bounds( dvar_to_bound.back() , var , bounds );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_reserved_cols( Index & col )
{
 // inert columns [see reserved_slots()], with no entry of the matrix
 for( int k = 0 ; k < f_rsv_cols ; ++k ) {
  idx_to_dvar.push_back( nullptr );
  dvar_to_bound.push_back( nullptr );
  lb[ col ] = ub[ col ] = 0;
  objective[ col ] = q_objective[ col ] = 0;
  xctype[ col ] = 'C';
  if( numquadrows == 0 ) {
   matcnt[ col ] = 0;
   matbeg[ col ] = ( col == 0 ) ? 0 : matbeg[ col - 1 ] + matcnt[ col - 1 ];
   }
  if( use_custom_names ) {
   const std::string name = "rsv_" + std::to_string( k );
   colname[ col ] = strcpy( new char[ name.length() + 1 ] , name.c_str() );
   }
  ++col;
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_reserved_rows( Index & row )
{
 // rows always satisfied [see reserved_slots()], with no entry
 for( int k = 0 ; k < f_rsv_rows ; ++k ) {
  idx_to_dcon.push_back( nullptr );
  sense[ row ] = 'L';
  rhs[ row ] = Inf< double >();
  rngval[ row ] = 0;
  if( numquadrows != 0 ) {
   matcnt[ row ] = 0;
   matbeg[ row ] = ( row == 0 ) ? 0 : matbeg[ row - 1 ] + matcnt[ row - 1 ];
   }
  if( use_custom_names ) {
   const std::string name = "rsv_" + std::to_string( k );
   rowname[ row ] = strcpy( new char[ name.length() + 1 ] , name.c_str() );
   }
  ++row;
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::set_column_bounds( OneVarConstraint * & slot ,
                                    const ColVariable & var ,
                       const std::vector< OneVarConstraint * > & bounds )
{
 slot = bounds.empty() ? nullptr : bounds.front();
 if( bounds.size() > 1 )
  m_more_bounds[ & var ].assign( bounds.begin() + 1 , bounds.end() );
 else
  m_more_bounds.erase( & var );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::get_column_bounds( int col , const ColVariable & var ,
                           std::vector< OneVarConstraint * > & bounds ) const
{
 bounds.clear();
 auto first = ( col < static_vars ) ? svar_to_bound[ col ]
                                    : dvar_to_bound[ col - static_vars ];
 if( ! first )
  return;

 bounds.push_back( first );
 if( m_more_bounds.empty() )
  return;

 auto it = m_more_bounds.find( & var );
 if( it != m_more_bounds.end() )
  bounds.insert( bounds.end() , it->second.begin() , it->second.end() );
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::objective_weight( const Function * f ) const
{
 if( f_obj_weight.empty() )
  return( 1 );
 auto obj = memo_cast< const Objective * >( f->get_Observer() );
 if( ! obj )
  return( 1 );
 auto it = f_obj_weight.find( obj->get_Block() );
 return( it == f_obj_weight.end() ? 1 : it->second );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPSolver::objective_coefficients(
					      const ColVariable & var ) const
{
 std::array< double , 2 > c = { 0 , 0 };
 for( auto * i : var.active_stuff() ) {
  auto obj = memo_cast< const FRealObjective * >( i );
  if( ( ! obj ) ||
      ( ! BFS_set.count( const_cast< Block * >( obj->get_Block() ) ) ) ||
      is_objective_excluded( obj->get_Block() ) )
   continue;
  auto f = obj->get_function();
  const double w = objective_weight( f );
  if( auto lf = memo_cast< const LinearFunction * >( f ) ) {
   const auto k = lf->is_active( & var );
   if( k < lf->get_num_active_var() )
    c[ 0 ] += w * lf->get_coefficient( k );
   }
  else
   if( auto qf = memo_cast< const DQuadFunction * >( f ) ) {
    const auto k = qf->is_active( & var );
    if( k < qf->get_num_active_var() ) {
     c[ 0 ] += w * qf->get_linear_coefficient( k );
     c[ 1 ] += w * qf->get_quadratic_coefficient( k );
     }
    }
  }
 return( c );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > MILPSolver::removal_deltas(
			      const FunctionModVars * mod , Block::Index k ) const
{
 constexpr double NaN = std::numeric_limits< double >::quiet_NaN();
 std::array< double , 2 > d = { NaN , NaN };
 const double w = objective_weight( mod->function() );
 const bool quad = memo_cast< const DQuadFunction * >( mod->function() );
 if( auto r = memo_cast< const C05FunctionModVarsRngd * >( mod ) ) {
  if( r->has_linear_delta() )
   d[ 0 ] = w * r->linear_delta()[ k ];
  if( auto qr = memo_cast< const DQuadFunctionModVarsRngd * >( mod ) )
   d[ 1 ] = w * qr->quadratic_delta()[ k ];
  }
 else
  if( auto b = memo_cast< const C05FunctionModVarsSbst * >( mod ) ) {
   if( b->has_linear_delta() )
    d[ 0 ] = w * b->linear_delta()[ k ];
   if( auto qb = memo_cast< const DQuadFunctionModVarsSbst * >( mod ) )
    d[ 1 ] = w * qb->quadratic_delta()[ k ];
   }
 if( ! quad )
  d[ 1 ] = 0;  // a linear Function has no quadratic coefficient
 return( d );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::refresh_weights( void )
{
 // the weight of the Objective of each Block of v_BFS, the product along
 // the path from f_Block, whose own weight is excluded: the father of a
 // Block is the one among whose sub-Block it is, which comes before it in
 // v_BFS, and not its get_f_Block(), which a Solver may have changed
 // meanwhile (say, BendersBFunction, which makes itself the father of its
 // subproblem)
 f_obj_weight.clear();
 std::unordered_map< const Block * , double > w;
 if( ! v_BFS.empty() )
  w[ v_BFS.front() ] = 1;  // f_Block
 for( auto b : v_BFS ) {
  const double wb = w[ b ];
  if( wb != 1 )
   f_obj_weight[ b ] = wb;
  for( auto son : b->get_nested_Blocks() )
   w[ son ] = wb * son->get_objective_weight();
  }

 // the constraints weight of the Block of this Solver concerns the
 // Constraint outside of it only, which are not in the problem
 f_cons_weight_cache.clear();
 f_cons_weighted = std::any_of( v_BFS.begin() , v_BFS.end() ,
                                [ this ]( const Block * b ) {
                                 return( ( b != f_Block ) &&
                                   ( b->get_constraints_weight() != 1 ) );
                                 } );

 // the fathers as above, for constraints_weight()
 f_BFS_father.clear();
 if( f_cons_weighted )
  for( auto b : v_BFS )
   for( auto son : b->get_nested_Blocks() )
    f_BFS_father[ son ] = b;
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::weight_modification( const BlockWeightMod * mod )
{
 const Block * changed = mod->get_Block();
 refresh_weights();

 // the terms in Variable that are not columns are constants in the
 // Objective and in the sides, with the weights of when they were loaded
 if( ! f_out_vars.empty() ) {
  f_reset = true;
  return;
  }

 // whether b is the Block whose weights have changed or is below it, along
 // the sub-Block as for the weights [see refresh_weights()]
 std::set< const Block * > under = { changed };
 for( std::vector< const Block * > open = { changed } ; ! open.empty() ; ) {
  const auto b = open.back();
  open.pop_back();
  for( auto son : b->get_nested_Blocks() )
   if( under.insert( son ).second )
    open.push_back( son );
  }
 auto below = [ & under ]( const Block * b ) {
  return( under.count( b ) > 0 );
  };

 /* The weight of the Objective: the linear part of the Objective of the
  * problem is built again out of all the Block, with their weights, and the
  * constant with it; so is the diagonal of the quadratic part, which changes
  * only in the columns of a Block below the changed one with a quadratic
  * coefficient that is not 0, the only ones given to the back-end [see
  * set_quadratic_objective()]. The off-diagonal terms of such a Block, or an
  * Objective of another kind, have the problem loaded again whole. */

 if( mod->which() & BlockWeightMod::eObjective ) {
  std::vector< double > obj( numcols , 0 );
  std::vector< double > qobj( numcols , 0 );
  std::vector< bool > qchanged( numcols , false );
  double cst = 0;
  const auto quadratic = [ & ]( const Block * qb , const auto * f ,
                                double w ) {
   const bool in = below( qb );
   for( const auto & el : f->get_v_var() ) {
    const auto k = index_of_variable( std::get< 0 >( el ) );
    if( k == Inf< int >() )
     return( false );
    obj[ k ] += w * std::get< 1 >( el );
    qobj[ k ] += w * std::get< 2 >( el );
    if( in && ( std::get< 2 >( el ) != 0 ) )
     qchanged[ k ] = true;
    }
   return( true );
   };
  for( auto qb : v_BFS ) {
   if( is_objective_excluded( qb ) )
    continue;
   auto o = memo_cast< const FRealObjective * >( qb->get_objective() );
   if( ! o )
    continue;
   const auto it = f_obj_weight.find( qb );
   const double w = ( it == f_obj_weight.end() ? 1 : it->second );
   cst += w * o->get_constant_term();
   auto f = o->get_function();
   if( auto lf = memo_cast< const LinearFunction * >( f ) ) {
    for( const auto & el : lf->get_v_var() ) {
     const auto k = index_of_variable( el.first );
     if( k == Inf< int >() ) {  // not a column [see f_out_vars]
      f_reset = true;
      return;
      }
     obj[ k ] += w * el.second;
     }
    continue;
    }
   if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
    if( below( qb ) ) {
     v_off_diag_term nd;
     qf->get_v_nd_var( nd );
     if( ! nd.empty() ) {
      f_reset = true;
      return;
      }
     }
    if( ! quadratic( qb , qf , w ) ) {
     f_reset = true;
     return;
     }
    continue;
    }
   if( auto df = memo_cast< const DQuadFunction * >( f ) ) {
    if( ! quadratic( qb , df , w ) ) {
     f_reset = true;
     return;
     }
    continue;
    }
   f_reset = true;
   return;
   }
  constant_value = cst;
  set_linear_objective( obj );
  if( f_reset )
   return;

  std::vector< int > qcols;
  std::vector< double > qvals;
  for( int k = 0 ; k < numcols ; ++k )
   if( qchanged[ k ] ) {
    qcols.push_back( k );
    qvals.push_back( qobj[ k ] );
    }
  if( ! qcols.empty() )
   set_quadratic_objective( qcols , qvals );
  if( f_reset )
   return;
  }

 /* The constraints weight: the coefficient of each Variable of a Block
  * below the changed one in each row outside of it, which is the only one
  * whose weight changes, is computed again; a quadratic row is not
  * supported with a constraints weight [see scan_constraint()], and the
  * problem is then loaded again whole. */

 if( mod->which() & BlockWeightMod::eConstraints ) {
  std::vector< const FRowConstraint * > rows;
  std::vector< int > cols;
  std::vector< double > vals;
  bool reload = false;
  for( auto vb : v_BFS ) {
   if( ( ! below( vb ) ) || reload )
    continue;
   vb->for_each_variable_group( [ & ]( const BaseGroup & group ) {
     group.for_each_as< ColVariable >( [ & ]( const ColVariable & var ) {
       const int col = index_of_variable( & var );
       if( col == Inf< int >() )
        return;
       for( auto * i : var.active_stuff() ) {
        // a constraints weight is not supported in a ConeConstraint
        // [see check_cone()]
        if( auto cone = cast_active< ConeConstraint >( i ) ) {
         if( is_mine( cone->get_Block() ) &&
             ( constraints_weight( & var , cone ) != 1 ) )
          throw( std::invalid_argument( "MILPSolver::weight_modification: "
           "a constraints weight [see Block::set_constraints_weight()] in "
           "a ConeConstraint, which is not separable by Block, is not "
           "supported" ) );
         continue;
         }
        auto row = cast_active< FRowConstraint >( i );
        if( ( ! row ) || ( ! is_mine( row->get_Block() ) ) ||
            below( row->get_Block() ) )
         continue;
        auto lf = memo_cast< const LinearFunction * >(
						      row->get_function() );
        if( ! lf ) {
         reload = true;
         return;
         }
        double c = 0;
        for( const auto & pr : lf->get_v_var() )
         if( pr.first == & var )
          c += pr.second;
        rows.push_back( row );
        cols.push_back( col );
        vals.push_back( c * constraints_weight( & var , row ) );
        }
       } );
     } );
   }
  if( reload ) {
   f_reset = true;
   return;
   }
  if( ! rows.empty() )
   set_matrix_coefficients( rows , cols , vals );
  }
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::constraints_weight( const Variable * var ,
                                       const Constraint * con ) const
{
 if( ! f_cons_weighted )
  return( 1 );

 const Block * vb = var->get_Block();
 const Block * cb = con->get_Block();
 if( vb == cb )
  return( 1 );

 const auto key = std::make_pair( vb , cb );
 if( auto it = f_cons_weight_cache.find( key ) ;
     it != f_cons_weight_cache.end() )
  return( it->second );

 // go up from the Block of the Variable, by the fathers in the problem
 // [see refresh_weights()], to the closest Block that contains both; a Block
 // that is not in the problem has only its own father
 const auto father = [ this ]( const Block * b ) -> const Block * {
  const auto it = f_BFS_father.find( b );
  return( it == f_BFS_father.end() ? nullptr : it->second );
  };
 const auto in_problem = [ this , & father ]( const Block * b ) {
  return( ( b == f_Block ) || father( b ) );
  };

 double s = 1;
 if( in_problem( vb ) && in_problem( cb ) ) {
  std::vector< const Block * > up;
  for( auto b = cb ; b ; b = father( b ) )
   up.push_back( b );
  for( auto b = vb ; std::find( up.begin() , up.end() , b ) == up.end() ;
       b = father( b ) )
   s *= b->get_constraints_weight();
  }
 else
  s = vb->get_constraints_weight( cb );

 f_cons_weight_cache.emplace( key , s );
 return( s );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::row_sides( int i , double & lo , double & hi ) const
{
 switch( sense[ i ] ) {
  case( 'L' ): lo = - Inf< double >();
               hi = rhs[ i ];
               break;
  case( 'G' ): lo = rhs[ i ];
               hi = Inf< double >();
               break;
  case( 'E' ): lo = hi = rhs[ i ];
               break;
  case( 'R' ): if( rngval[ i ] > 0 ) {
                lo = rhs[ i ];
                hi = rhs[ i ] + rngval[ i ];
                }
               else {
                lo = rhs[ i ] + rngval[ i ];
                hi = rhs[ i ];
                }
               break;
  default:
   throw( std::invalid_argument( "MILPSolver::row_sides: row " +
				 std::to_string( i ) + " has sense " +
				 std::string( 1 , sense[ i ] ) ) );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::dense_qp_layout( DenseQP & qp ,
				  std::vector< double > & shift ,
				  std::vector< double > & rl ,
				  std::vector< double > & ru ) const
{
 const double inf = qp.inf;
 auto side = [ inf ]( double v ) {
  return( v >= inf ? inf : ( v <= - inf ? - inf : v ) );
  };

 // a fixed column is not in the QP, unless all the columns are fixed
 qp.xfix.assign( numcols , 0 );
 qp.pos.assign( numcols , -1 );
 qp.col.clear();
 for( int j = 0 ; j < numcols ; ++j )
  if( ( lb[ j ] == ub[ j ] ) && ( std::abs( lb[ j ] ) < inf ) )
   qp.xfix[ j ] = lb[ j ];
  else {
   qp.pos[ j ] = qp.col.size();
   qp.col.push_back( j );
   }
 if( qp.col.empty() )
  for( int j = 0 ; j < numcols ; ++j ) {
   qp.pos[ j ] = j;
   qp.col.push_back( j );
   }
 qp.n = qp.col.size();

 // the part of each row on the fixed columns, and whether the row has
 // entries on the others
 shift.assign( numrows , 0 );
 std::vector< char > used( numrows , 0 );
 for( int j = 0 ; j < numcols ; ++j )
  for( int k = matbeg[ j ] ; k < matbeg[ j ] + matcnt[ j ] ; ++k )
   if( qp.pos[ j ] >= 0 )
    used[ matind[ k ] ] = 1;
   else
    shift[ matind[ k ] ] += matval[ k ] * qp.xfix[ j ];

 // the sides of each row, and the rows that are in the QP
 rl.resize( numrows );
 ru.resize( numrows );
 qp.row.clear();
 qp.rpos.assign( numrows , -1 );
 for( int i = 0 ; i < numrows ; ++i ) {
  row_sides( i , rl[ i ] , ru[ i ] );
  if( sense[ i ] != 'E' ) {
   rl[ i ] = side( rl[ i ] );
   ru[ i ] = side( ru[ i ] );
   }
  if( ( rl[ i ] <= - inf ) && ( ru[ i ] >= inf ) )
   continue;
  if( ( ! used[ i ] ) && ( rl[ i ] <= shift[ i ] ) &&
      ( shift[ i ] <= ru[ i ] ) )
   continue;
  qp.rpos[ i ] = qp.row.size();
  qp.row.push_back( i );
  }
 qp.m = qp.row.size();
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::dense_qp_vectors( DenseQP & qp ,
				   const std::vector< double > & shift ,
				   const std::vector< double > & rl ,
				   const std::vector< double > & ru ,
				   bool hessian ) const
{
 const int n = qp.n;
 const int m = qp.m;
 const int sign = qp.sign;
 const double inf = qp.inf;
 auto side = [ inf ]( double v ) {
  return( v >= inf ? inf : ( v <= - inf ? - inf : v ) );
  };

 // the objective: c' x + sum_j q_j x_j^2 + sum_k ndq_k x_i x_j is
 // 1/2 x' H x + f' x with H_jj = 2 q_j and H_ij = H_ji = ndq_k; the term
 // H_ij x_i x_j / 2 of an entry on a fixed column goes to the linear term,
 // or to the constant if both columns are fixed
 qp.f.assign( n , 0 );
 if( hessian )
  qp.H.assign( std::size_t( n ) * n , 0 );
 qp.fconst = 0;
 auto add_H = [ & ]( int i , int j , double h ) {
  const int pi = qp.pos[ i ];
  const int pj = qp.pos[ j ];
  if( ( pi >= 0 ) && ( pj >= 0 ) ) {
   if( hessian )
    qp.H[ std::size_t( pi ) * n + pj ] += h;
   }
  else if( pi >= 0 )
   qp.f[ pi ] += h * qp.xfix[ j ] / 2;
  else if( pj >= 0 )
   qp.f[ pj ] += h * qp.xfix[ i ] / 2;
  else
   qp.fconst += h * qp.xfix[ i ] * qp.xfix[ j ] / 2;
  };

 for( int j = 0 ; j < numcols ; ++j ) {
  if( qp.pos[ j ] >= 0 )
   qp.f[ qp.pos[ j ] ] += sign * objective[ j ];
  else
   qp.fconst += sign * objective[ j ] * qp.xfix[ j ];
  if( q_objective[ j ] != 0 )
   add_H( j , j , sign * 2 * q_objective[ j ] );
  }
 for( std::size_t k = 0 ; k < ndq_objective.size() ; ++k ) {
  const int i = ndq_rowind[ k ];
  const int j = ndq_colind[ k ];
  const double v = sign * ndq_objective[ k ];
  if( i == j )
   add_H( i , i , 2 * v );
  else {
   add_H( i , j , v );
   add_H( j , i , v );
   }
  }

 // the bounds of the columns, and the sides of the rows less their part
 // on the fixed columns
 qp.lb.resize( n );
 qp.ub.resize( n );
 for( int k = 0 ; k < n ; ++k ) {
  qp.lb[ k ] = side( lb[ qp.col[ k ] ] );
  qp.ub[ k ] = side( ub[ qp.col[ k ] ] );
  }

 qp.rl.resize( m );
 qp.ru.resize( m );
 for( int r = 0 ; r < m ; ++r ) {
  const int i = qp.row[ r ];
  qp.rl[ r ] = ( rl[ i ] <= - inf ) ? - inf : rl[ i ] - shift[ i ];
  qp.ru[ r ] = ( ru[ i ] >= inf ) ? inf : ru[ i ] - shift[ i ];
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::make_dense_qp( DenseQP & qp , int sign , double inf ) const
{
 qp.sign = sign;
 qp.inf = inf;
 std::vector< double > shift , rl , ru;
 dense_qp_layout( qp , shift , rl , ru );
 dense_qp_vectors( qp , shift , rl , ru , true );

 // the rows, dense and row-major, from the columns of MILPSolver
 const int n = qp.n;
 qp.A.assign( std::size_t( qp.m ) * n , 0 );
 for( int k = 0 ; k < n ; ++k ) {
  const int j = qp.col[ k ];
  for( int h = matbeg[ j ] ; h < matbeg[ j ] + matcnt[ j ] ; ++h )
   if( const int r = qp.rpos[ matind[ h ] ] ; r >= 0 )
    qp.A[ std::size_t( r ) * n + k ] += matval[ h ];
  }
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::refresh_dense_qp( DenseQP & qp ) const
{
 if( f_changed & kSense )  // H changes sign
  return( false );

 // the same columns, in the same order, and the same rows, in any order
 // (a back-end may have put them in an order of its own)
 DenseQP lay;
 lay.inf = qp.inf;
 std::vector< double > shift , rl , ru;
 dense_qp_layout( lay , shift , rl , ru );
 if( ( lay.pos != qp.pos ) || ( lay.rpos.size() != qp.rpos.size() ) ||
     ( lay.m != qp.m ) )
  return( false );
 for( std::size_t i = 0 ; i < lay.rpos.size() ; ++i )
  if( ( lay.rpos[ i ] >= 0 ) != ( qp.rpos[ i ] >= 0 ) )
   return( false );

 qp.xfix = std::move( lay.xfix );
 dense_qp_vectors( qp , shift , rl , ru , false );
 return( true );
 }

/*--------------------------------------------------------------------------*/

std::vector< double > MILPSolver::dense_qp_x( const DenseQP & qp ,
					      const double * x ) const
{
 std::vector< double > xx( qp.xfix );
 for( int k = 0 ; k < qp.n ; ++k )
  xx[ qp.col[ k ] ] = x[ k ];
 return( xx );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::dense_qp_fixed_rc( const DenseQP & qp ,
				    const std::vector< double > & x ,
				    const std::vector< double > & pi ,
				    std::vector< double > & rc ) const
{
 if( qp.n == numcols )
  return;

 std::vector< double > g( numcols , 0 );  // grad f( x ) - A' pi
 for( int j = 0 ; j < numcols ; ++j ) {
  g[ j ] = objective[ j ] + 2 * q_objective[ j ] * x[ j ];
  for( int h = matbeg[ j ] ; h < matbeg[ j ] + matcnt[ j ] ; ++h )
   g[ j ] -= matval[ h ] * pi[ matind[ h ] ];
  }
 for( std::size_t k = 0 ; k < ndq_objective.size() ; ++k ) {
  const int i = ndq_rowind[ k ];
  const int j = ndq_colind[ k ];
  const double v = ndq_objective[ k ];
  if( i == j )
   g[ i ] += 2 * v * x[ i ];
  else {
   g[ i ] += v * x[ j ];
   g[ j ] += v * x[ i ];
   }
  }
 for( int j = 0 ; j < numcols ; ++j )
  if( qp.pos[ j ] < 0 )
   rc[ j ] = g[ j ];
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::scan_objective( const FRealObjective * obj , double w )
{
 // DEBUG_LOG( "MILPSolver::scan_objective() " << *obj );

 constant_value += w * obj->get_constant_term();

 // important note: a ColVariable may appear in multiple FRealObjective, this
 // meaning that all the corresponding terms will be present in the final
 // objective summed together (the Objective of a Block is the sum of its own
 // Objective plus the Objective of all its sub-Block, recursively); this is
 // why the "+=" below, each time a new linear or quadratic coefficient is
 // found it has to be *added* to ones already there (initialised to 0, hence
 // if the ColVariable appears only once this is equivalent to the fact that
 // the final coefficients are the ones found there)

 // the term a x + q x^2 of a Variable, which is a constant at its value if
 // the Variable is not a column of the problem
 const Function * f = obj->get_function();
 auto term = [ & ]( const ColVariable * v , double a , double q ) {
  if( const int k = index_of_variable( v ) ; k < Inf< int >() ) {
   objective[ k ] += w * a;
   q_objective[ k ] += w * q;
   return;
   }
  const double x = v->get_value();
  constant_value += w * ( a + q * x ) * x;
  f_out_vars.emplace_back( v , x );
  f_out_fun.insert( f );
  };

 if( auto * lf = memo_cast< const LinearFunction * >( f ) ) {
  /* Linear objective function */
  for( auto el : lf->get_v_var() )
   term( el.first , el.second , 0 );

  return;
  }

 if( auto * qf = memo_cast< const QuadFunction * >( f ) ) {
  /* Non separable Quadratic objective function */

  // Firstly, fill the linear and diagonal part of the
  // quadratic function.
  for( auto el : qf->get_v_var() )
   term( std::get< 0 >( el ) , std::get< 1 >( el ) , std::get< 2 >( el ) );

  // Now get sparse matrix related to the off diagonal terms
  v_off_diag_term nd_terms; // vector of tuples in the form (Idx,Idx,value)
  qf->get_v_nd_var( nd_terms );
  numnnzq = nd_terms.size();

  // Quadratic vectors allocation - - - - - - - - - -- - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ndq_objective.resize( numnnzq, 0 );
  ndq_rowind.resize( numnnzq, 0 );
  ndq_colind.resize( numnnzq, 0 );

  for( int i = 0 ; i < numnnzq ; ++i  ) {
   auto el_nd = nd_terms[ i ];

   // Start from local idx and retrieve global index
   auto * v1 = qf->get_active_var( std::get< 0 >( el_nd ) );
   auto * v2 = qf->get_active_var( std::get< 1 >( el_nd ) );

   int global_idx1 = index_of_variable( memo_cast< ColVariable * >( v1 ) );
   int global_idx2 = index_of_variable( memo_cast< ColVariable * >( v2 ) );
   if( ( global_idx1 == Inf< int >() ) || ( global_idx2 == Inf< int >() ) )
    refuse( "MILPSolver::scan_objective: an off-diagonal quadratic term of "
            "the Objective in a Variable that is not a column of the "
            "problem is not supported" );

   ndq_rowind[ i ] = global_idx1;
   ndq_colind[ i ] = global_idx2;
   ndq_objective[ i ] = w * std::get< 2 >( el_nd );
   }

  return;
  }

 if( auto * qf = memo_cast< const DQuadFunction * >( f ) ) {
  /* Separable Quadratic objective function */
  for( auto el : qf->get_v_var() )
   term( std::get< 0 >( el ) , std::get< 1 >( el ) , std::get< 2 >( el ) );

  return;
  }

 // the natural representation of a PolyhedralFunctionBlock, which a
 // :MILPSolver reads only in its linearized one
 if( memo_cast< const PolyhedralFunction * >( obj->get_function() ) )
  throw( std::invalid_argument(
             "MILPSolver::scan_objective: the Objective of a " +
             obj->get_Block()->classname() + " is a PolyhedralFunction: a "
             "PolyhedralFunctionBlock has to be in its linearized "
             "representation (static_variables 1 in its BlockConfig)" ) );

 throw( std::invalid_argument(
            "MILPSolver::scan_objective: "
            "unknown type of Objective Function" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::progress( double incumbent , double bound , long nodes )
{
 std::lock_guard< std::mutex > guard( f_progress_mutex );
 // NaN at the start of compute(), so that the first state is always given
 if( ( incumbent == f_progress.incumbent ) && ( bound == f_progress.bound ) )
  return;
 f_progress.incumbent = incumbent;
 f_progress.bound = bound;
 f_progress.nodes = nodes;
 f_progress.time = std::chrono::duration< double >(
		    std::chrono::steady_clock::now() -
		    f_progress_start ).count();
 for( auto & ev : v_events[ eProgress ] )
  ev();
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- MODIFICATIONS ------------------------------*/
/*--------------------------------------------------------------------------*/

void MILPSolver::get_col_solution( std::vector< double > & x )
{
 PhaseTimer timer( *this , ePhaseSolution );
 // the solution goes through the Variable of the Block, which is therefore
 // locked with the identity of the Solver unless it owns it already, and
 // given back also if writing it throws
 BlockLock lck( f_Block , f_id );
 if( ! lck )
  throw( std::runtime_error( "MILPSolver::get_col_solution: unable to lock "
                             "the Block" ) );
 get_var_solution( nullptr );
 x.resize( numcols );
 for( int i = 0 ; i < numcols ; ++i ) {
  auto var = variable_with_index( i );
  x[ i ] = var ? var->get_value() : 0;
  }
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::set_objective_limit_of( OFValue v )
{
 const double none = std::numeric_limits< double >::quiet_NaN();

 if( ( ( objsense != 1 ) && ( objsense != -1 ) ) || ( ! std::isfinite( v ) ) )
  return( none );

 // made weaker by the accuracy of the Solver
 const double slack = objective_slack( v );
 const double limit = ( objsense == 1 ) ? v + slack : v - slack;
 return( set_objective_limit( limit ) ? limit : none );

 }  // end( MILPSolver::set_objective_limit_of )

/*--------------------------------------------------------------------------*/

double MILPSolver::objective_slack( double v ) const
{
 const double scale = std::max( 1.0 , std::abs( v ) );
 double slack = 1e-6 * scale;
 if( const double rel = get_dbl_par( dblRelAcc ) ;
     std::isfinite( rel ) && ( rel > 0 ) )
  slack = std::max( slack , rel * scale );
 if( const double abs = get_dbl_par( dblAbsAcc ) ;
     std::isfinite( abs ) && ( abs > 0 ) )
  slack = std::max( slack , abs );
 return( slack );
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::low_precision_gap( void )
{
 const double ub = get_ub();
 const double lb = get_lb();
 if( ! ( std::isfinite( ub ) && std::isfinite( lb ) ) )
  return( std::numeric_limits< double >::quiet_NaN() );
 return( ub - lb );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::within_accuracy( void )
{
 const double gap = low_precision_gap();
 if( ! std::isfinite( gap ) )
  return( false );

 // the relative accuracy is measured on the value of the solution, which is
 // within the gap of the bound that Solver.h measures it on
 const double bound = get_var_value();
 const double rel = get_dbl_par( dblRelAcc );
 const double abs = get_dbl_par( dblAbsAcc );
 return( ( std::isfinite( rel ) && ( rel > 0 ) &&
           ( gap <= rel * std::max( 1.0 , std::abs( bound ) ) ) ) ||
         ( std::isfinite( abs ) && ( abs > 0 ) && ( gap <= abs ) ) );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::compute( bool changedvars )
{
 // lock the Solver mutex, which is given back however this method is left,
 // also by an exception of the back-end, after the lock of the Block
 std::unique_lock< Solver > self( *this );

 // dblMaxTime counts from here, or from the first of the calls that a
 // derived class makes one compute() of [see time_left()]
 if( ! f_keep_start )
  f_compute_start = std::chrono::steady_clock::now();

 // the estimate of the optimal value serves this call only, whatever way
 // out it takes [see set_value_estimate()]
 const OFValue est_end = std::exchange( f_est_end ,
		       std::numeric_limits< OFValue >::quiet_NaN() );
 PhaseTimer timer( *this , ePhaseCompute );
 PhaseTimer no_sol( *this , ePhaseSolution , false );  // in ePhaseCompute
 const auto times = f_phase_time;  // for the log at the end

 // whatever certificate the previous solve left behind is stale
 f_dual_direction_value = std::numeric_limits< OFValue >::quiet_NaN();

 // separation may happen during this compute() either via the derived
 // Solver's cut callback (CutSepPar > 0) or via the explicit LP cut
 // separation loop driven here when intRelaxIntVars == 2; in both cases
 // we need write access to the Block (the cut callback can write the LP
 // solution into the Variable; the explicit loop does the same via
 // get_var_solution()), so a full lock() is acquired, and so it is when
 // the solution is checked [see dblKKTTol and may_check_solution()], which
 // writes it in the Block. Otherwise the Block is only read_lock()-ed for
 // the duration of process_modifications
 const bool may_separate = ( CutSepPar > 0 ) || ( relax_int_vars == 2 ) ||
                           ( kkt_tol > 0 ) || safe_bound ||
                           may_check_solution();

 // a Block that cannot be locked is reported by the return value, as
 // Solver::compute() prescribes, and leaves no solution behind; a Block
 // that is locked is given back however this method is left, also by an
 // exception of the back-end
 BlockLock lck( f_Block , f_id , ! may_separate );
 if( ! lck ) {
  sol_status = kBlockLocked;
  return( kBlockLocked );
  }

 // a problem refused before [see refuse()] is loaded again, rather than
 // solving what had been loaded of it: a parameter (say, intRelaxIntVars)
 // may have changed since, and if not it is refused again; the load reads
 // the Block as it is, so the Modification issued so far are ignored, as
 // after any other load of process_modifications(); if the load, or a
 // Modification, throws, the locks are given back before the exception
 // leaves
 // (while the costs in the solver are not those of the Block the queue
 // waits for them to come back [see write_obj_coefs()])
 try {
  PhaseTimer model( *this , ePhaseModel );
  if( ! f_obj_written ) {
   if( load_refused ) {
    f_reset = false;
    load_problem();
    mod_clear();
    }
   MILPSolver::process_modifications();

   // a Variable that is not a column is a constant at its value, which
   // changedvars says may have changed [see outside_changed()]
   if( changedvars && outside_changed() )
    load_problem();
   }
  }
 catch( ... ) {
  lck.unlock();
  throw;
  }

 // the pool is kept out of the model only if this solve gives it back
 if( ! cut_pool_enforced() )
  flush_cut_pool();

 if( ! may_separate )
  lck.unlock();  // no separation: release the read lock early

 // optional logging: gated by both a non-null log stream and the
 // SMS++-semantic intLogVerb >= 2 (captured at set_par() time as
 // log_verbosity, see comment in MILPSolver.h)
 const int log_verb = ( f_log ) ? log_verbosity : 0;

 // dispatch to the derived class for the actual back-end solve - - - - - - -
 f_cutoff_stop = false;
 elapsed_iter = 0;
 check_tol = 0;
 if( follows_progress() ) {  // nothing known yet [see progress()]
  f_progress = { std::numeric_limits< double >::quiet_NaN() ,
		 std::numeric_limits< double >::quiet_NaN() , -1 , 0 };
  f_progress_start = std::chrono::steady_clock::now();
  }

 // a back-end that cannot get from the system the threads it asks for
 // (std::system_error, as std::thread throws when pthread_create() fails
 // with EAGAIN, the process or its user being at its limit of threads or of
 // address space) has not solved the model: that is kError, as any other
 // failure of the back-end, and not an exception that would leave this
 // Solver and the Block locked
 const auto guts = [ this ]() -> int {
  try {
   return( guts_of_compute() );
   }
  catch( const std::system_error & e ) {
   std::cerr << "MILPSolver::compute: warning: the back-end failed with \""
	     << e.what() << "\" [" << e.code() << "], the model was not "
	     << "solved" << std::endl;
   return( sol_status = kError );
   }
  };

 // a row with its lhs above its rhs needs no back-end to be infeasible
 // [see track_inverted_row()]; otherwise, the optimal basis of the last
 // solve answers first, if only bounds have changed since [see
 // intCertifyBasis]
 int sts = kUnEval;
 f_inverted_stop = ! f_inverted_rows.empty();
 if( f_inverted_stop )
  sts = ( sol_status = kInfeasible );
 else {
  if( ( certify_basis > 0 ) && f_bounds_only && ( relax_int_vars != 2 ) &&
      ( f_cert_run < certify_basis ) )
   sts = timed( ePhaseGuts , [ this ] { return( certify_bounds() ); } );
  if( sts == kUnEval ) {
   // the end of the estimate that the optimum is not worse than, made
   // weaker by the accuracy, limits the solutions of a MIP; if none is found
   // within it, the estimate was wrong, and the problem is solved again
   // without it [see compute() in MILPSolver.h]
   // (a back-end may also end kOK with a solution worse than the limit,
   // which is then no answer either, and the presolve of a back-end may
   // find that the limit leaves no solution and say "infeasible or
   // unbounded", which is kUnbounded: the limit cuts no ray, hence a
   // problem that is unbounded is so also without it)
   const double limit = ( ( int_vars > 0 ) && ( relax_int_vars != 2 ) ) ?
    set_objective_limit_of( est_end ) :
    std::numeric_limits< double >::quiet_NaN();
   sts = timed( ePhaseGuts , guts );
   if( ! std::isnan( limit ) ) {
    reset_objective_limit();
    ++f_num_est_limits;
    const auto worse = [ this , limit ]( double v ) {
     return( ( objsense == 1 ) ? ( v > limit ) : ( v < limit ) );
     };
    if( ( ! f_cutoff_stop ) &&
        ( ( sts == kInfeasible ) || ( sts == kCutOff ) ||
          ( sts == kUnbounded ) ||
          ( ( sts == kOK ) && ( ( ! has_var_solution() ) ||
                                worse( get_var_value() ) ) ) ) ) {
     ++f_num_est_retries;
     sts = timed( ePhaseGuts , guts );
     }
    }
   ++f_num_solved;
   f_cert_run = 0;
   }
  else {
   ++f_num_certified;
   ++f_cert_run;
   }
  }

 // a continuous problem solved with no proof of optimality (kLowPrecision)
 // is solved as far as the caller is concerned if the gap between the
 // bounds of its solution is within the accuracy asked; otherwise the
 // back-end may solve it once more in some other way, after which the gap
 // is looked at again [see low_precision_retry()]
 if( ( sts == kLowPrecision ) && ( ! f_cutoff_stop ) &&
     ( ( int_vars == 0 ) || relax_int_vars ) ) {
  if( ( ! within_accuracy() ) && low_precision_retry( true ) ) {
   sts = timed( ePhaseGuts , guts );
   low_precision_retry( false );
   ++f_num_low_precision_retries;
   }
  if( ( sts == kLowPrecision ) && within_accuracy() )
   sts = sol_status = kOK;
  }

 // a run that the callback interrupted at a cutoff stopped where it was asked
 // to [see dblUpCutOff and dblLwCutOff in Solver.h], which is no error
 if( f_cutoff_stop && ( sts >= kError ) )
  sol_status = sts = kCutOff;

 // intRelaxIntVars == 2: explicit LP cut separation loop - - - - - - - - - -
 // (not with costs that are not those of the Block [see write_obj_coefs()])
 if( ( relax_int_vars == 2 ) && ( ! f_obj_written ) ) {
  if( log_verb >= 2 )
   *f_log << "MILPSolver::compute: starting LP cut separation loop "
	  << "(intRelaxIntVars == 2, max " << max_cut_passes << " passes)"
	  << std::endl;

  // save and restore precision so we don't perturb the caller's stream
  auto savprec = ( log_verb >= 2 ) ? f_log->precision() : std::streamsize( 0 );

  // a solve that gives a solution with no proof of optimality goes on as
  // an optimal one: its solution is still the point to separate
  for( int pass = 1 ;
       ( ( sts == kOK ) || ( sts == kLowPrecision ) ) &&
       ( pass < max_cut_passes ) ; ++pass ) {
   // write the LP solution into the Block Variable (so the separator can
   // see the right point); get_var_solution() with a nullptr Configuration
   // is the existing public API to do this
   get_var_solution( nullptr );

   // call the Block's separator; new dynamic Constraint reach this Solver
   // as BlockModAdd< FRowConstraint > queued in v_mod, those after the
   // mark taken before [see Solver::mods_after()], read in one step under
   // the active lock of the queue, since add_Modification() may come from
   // any thread, an NBModification among them included
   const auto mark = mod_back();
   f_Block->generate_dynamic_constraints();
   const auto new_mods = mods_after( mark ).size();

   if( log_verb >= 2 ) {
    f_log->precision( 10 );
    *f_log << "  pass " << pass << ": guts_of_compute -> sts = " << sts
	   << ", value = " << get_var_value()
	   << "; generate_dynamic_constraints -> " << new_mods
	   << " new Modification" << std::endl;
    }

   if( new_mods == 0 )
    break;                       // no new constraint: converged

   // process the new Modification (each will call the derived class's
   // add_dynamic_constraint() and update the back-end model)
   timed( ePhaseModel , [ this ] { MILPSolver::process_modifications(); } );

   // re-solve with the augmented model
   sts = timed( ePhaseGuts , guts );
   }

  if( log_verb >= 2 ) {
   f_log->precision( 10 );
   *f_log << "MILPSolver::compute: LP cut separation loop ended, sts = "
	  << sts << ", value = " << get_var_value() << std::endl;
   f_log->precision( savprec );
   }
  }

 // the check of the optimality conditions [see dblKKTTol] - - - - - - - - -
 // a solution that the back-end may have got wrong is checked in any case
 // (and the safe bound [see intSafeBound], out of the same duals)
 kkt_residuals.fill( std::numeric_limits< double >::quiet_NaN() );
 f_safe_bound = std::numeric_limits< double >::quiet_NaN();
 const double ktol = std::max( kkt_tol , check_tol );
 double kres = 0;
 if( ( ( ktol > 0 ) || safe_bound ) && ( sts == kOK ) ) {
  // the check writes the solution in the Block, which is lock()-ed still
  // unless a Modification of this call has made the model one that
  // may_check_solution() did not foresee: it is lock()-ed now, and a
  // solution that cannot be checked is not trusted
  BlockLock chk( f_Block , f_id );
  kres = chk ? check_kkt() : std::numeric_limits< double >::infinity();
  }
 if( ( ktol > 0 ) && ( kres > ktol ) ) {
  if( f_log && ( log_verbosity >= 1 ) ) {
   static const char * what[] = { "primal residual" , "dual residual" ,
				  "gap" };
   *f_log << "MILPSolver::compute: the solution fails the check of the "
	  << "optimality conditions at " << ktol << ":";
   for( int k = 0 ; k < 3 ; ++k )
    if( kkt_residuals[ k ] > ktol )
     *f_log << " " << what[ k ] << " " << kkt_residuals[ k ];
   *f_log << std::endl;
   }
  sts = kError;
  }

 // the back-end has now the problem it has last solved
 f_bounds_only = true;

 // the seconds of the phases in this compute() [see get_phase_time()]
 if( log_verb >= 2 ) {
  auto savprec = f_log->precision( 6 );
  *f_log << "MILPSolver::compute: seconds in the model "
	 << f_phase_time[ ePhaseModel ] - times[ ePhaseModel ]
	 << ", in guts_of_compute() "
	 << f_phase_time[ ePhaseGuts ] - times[ ePhaseGuts ]
	 << " (setup " << f_phase_time[ ePhaseSetup ] - times[ ePhaseSetup ]
	 << ", solve " << f_phase_time[ ePhaseSolve ] - times[ ePhaseSolve ]
	 << ")" << std::endl;
  f_log->precision( savprec );
  }

 lck.unlock();  // release the write lock at the end

 return( sts );  // and the Solver mutex goes with self
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::process_modifications( void )
{
 /* This function processes one modification after another, without any
  * attempt of optimization. Moreover, you have to be CAREFUL to write all
  * the cases in order from the most specialized to the more generic,
  * e.g., OneVarConstraintMod before RowConstraintMod before ConstraintMod,
  * otherwise the generic cases will intercept the more specialized ones. */

 // a back-end that is not reliable on a problem changed in place has it
 // loaded again whole as soon as a Modification changes more than data
 // that it updates in place [see modification_in_place()], unless it
 // takes the structure changed in place in the arrays [see
 // updates_structure_in_place()], which is then done by the handlers below
 // as for a back-end that changes its own model, anything they cannot do
 // having the problem loaded again whole
 if( reload_on_modification() && ( ! ( updates_in_place() &&
				      updates_structure_in_place() &&
				      structure_tracked() &&
				      queue_fits_in_place() ) ) ) {
  while( auto mod = pop() ) {
   if( ! bounds_only( mod.get() ) )
    f_bounds_only = false;
   if( outside_terms_change( mod.get() ) ||
       ( ! modification_in_place( mod.get() ) ) ) {
    f_reset = false;
    load_problem();
    mod_clear();
    break;
    }
   }
  return;
  }

 /* A change of the weights of a sub-Block is made in place, out of the
  * current state of the Block [see weight_modification()], which the
  * Modification still in the queue have changed already: it is made after
  * all of them, which are processed with the weights the back-end has. The
  * Objective is then built again whole, and the coefficients that the
  * constraints weights change are written again, whatever the
  * Modification before have written in them. */

 std::vector< sp_Mod > weights;

 // the flag of the handlers, down however this method is left
 struct InPlace {
  bool & f;
  InPlace( bool & flag , bool on ) : f( flag ) { f = on; }
  ~InPlace() { f = false; }
  } in_place( f_in_place_structure , reload_on_modification() );

 for( ; ; )                 // process all the Modification loop
  if( auto mod = pop() ) {  // get next Modification, if any
   auto pmod = mod.get();   // down to regular Modification *
   if( f_bounds_only && ( ! bounds_only( pmod ) ) )
    f_bounds_only = false;  // the last basis is no longer dual feasible

   // a search kept by the back-end only survives the Objective and
   // restrictions [see keeps_search()]: anything else of this Solver
   // reloads everything, the batches collected so far included
   if( keeps_search() && ( ! restricts_only( pmod ) ) &&
       ( ! is_excluded( const_cast< Block * >( pmod->get_Block() ) ) ) ) {
    f_bfmods.clear();
    f_bbmods.clear();
    f_brmods.clear();
    f_bvmods.clear();
    f_brows.clear();
    f_bcols.clear();
    f_bcvars.clear();
    f_brmv.clear();
    f_brmv_nquad = 0;
    f_held.clear();
    f_reset = false;
    load_problem();
    mod_clear();
    break;
    }

   // (a back-end that reloads in place has the problem loaded again whole
   // by a change of the weights, as before)
   const auto wmod = memo_cast< const BlockWeightMod * >( pmod );
   if( wmod && ( ! f_in_place_structure ) ) {
    if( ! is_excluded( const_cast< Block * >( wmod->get_Block() ) ) )
     weights.push_back( mod );
    continue;
    }

   // an NBModification, which changes the whole problem, or a change of
   // the terms in Variable that are not columns [see
   // outside_terms_change()]: reload everything, the batches collected so
   // far included
   if( memo_cast< const NBModification * >( pmod ) ||
       ( wmod && ( ! is_excluded( const_cast< Block * >(
					      wmod->get_Block() ) ) ) ) ||
       outside_terms_change( pmod ) ) {
    f_bfmods.clear();
    f_bbmods.clear();
    f_brmods.clear();
    f_bvmods.clear();
    f_brows.clear();
    f_bcols.clear();
    f_bcvars.clear();
    f_brmv.clear();
    f_brmv_nquad = 0;
    f_held.clear();
    f_reset = false;
    load_problem();
    mod_clear();            // all the remaining Modification must be ignored
    break;                  // all done
    }

   /* A change of a datum is collected with the ones that follow it, as
    * inside a group [see process_group_modification()], so that a stream
    * of them issued one by one, as a bundle method or a decomposition
    * does, is executed by kind in one operation of the back-end; anything
    * else closes the batch, which keeps the order between a change of a
    * datum and a change of the structure the datum lives in. */
   const bool mine =
    ( ! is_excluded( const_cast< Block * >( pmod->get_Block() ) ) ) &&
    ( ! touches_excluded_objective( pmod ) );

   /* A Modification this Solver does not act upon closes no batch [see
    * batch_leaf()]: a PolyhedralFunctionMod follows each change of the
    * rows that its PolyhedralFunctionBlock makes out of it, and were it to
    * close the batch the rows of a bundle of cuts, added or removed, would
    * come out one cut at a time. */
   if( memo_cast< const PolyhedralFunctionMod * >( pmod ) )
    continue;

   /* Rows added by Modification that follow one another, as the cuts of
    * the components of a decomposition, are added together; the batch of
    * the data and that of the rows never coexist, so that a change of a
    * datum is executed with the rows it may be about already there. */
   if( mine && batch_rows( pmod ) ) {
    f_held.push_back( mod );
    continue;
    }

   /* So are the whole columns added by groups that follow one another, as
    * the dual cuts of the components of a decomposition, one column each
    * [see batch_columns()]. */
   if( mine && batch_columns( pmod ) ) {
    f_held.push_back( mod );
    continue;
    }

   /* So are the rows removed by Modification that follow one another, as
    * the cuts a bundle method drops one at a time [see batch_removals()];
    * the batch owns the rows, which live in the Modification. */
   if( mine && batch_removals( pmod ) ) {
    f_held.push_back( mod );
    continue;
    }

   if( mine && ( ! memo_cast< const GroupModification * >( pmod ) ) ) {
    flush_columns();
    flush_rows();
    if( batch_leaf( pmod ) ) {
     f_held.push_back( mod );  // the batch points into it
     continue;
     }
    }

   flush_columns();
   flush_rows();
   flush_batch();
   f_held.clear();
   if( ! f_reset )
    guts_of_process_modifications( pmod );  // process the Modification

   // the ConeConstraint it removed are owned by it [see f_crmv]
   if( f_cone_rmv ) {
    f_cone_rmv = false;
    f_cheld.push_back( mod );
    }

   if( f_reset ) {
    f_reset = false;
    load_problem();         // reload everything
    mod_clear();            // all the remaining Modification must be ignored
    break;                  // all done
    }
   }
  else {                    // no more Modification to process
   flush_columns();
   flush_rows();
   flush_batch();
   f_held.clear();

   // the matrix kept up to date follows the rows and the columns added and
   // removed, in one pass [see apply_pending_structure()]
   if( ( ! f_reset ) && structure_tracked() ) {
    apply_pending_structure();
    #ifdef MILPSolver_CHECK_IN_PLACE
     if( ! f_reset )
      check_in_place();
    #endif
    }

   if( f_reset ) {
    f_reset = false;
    load_problem();         // reload everything
    mod_clear();
    break;
    }
   bool reloaded = false;
   for( const auto & mod : weights ) {
    weight_modification( static_cast< const BlockWeightMod * >( mod.get() ) );
    if( f_reset ) {
     f_reset = false;
     load_problem();        // reload everything
     mod_clear();
     reloaded = true;
     break;
     }
    }

   // the ConeConstraint are read once the whole queue has been processed
   if( ! reloaded ) {
    flush_cones();
    if( f_reset ) {
     f_reset = false;
     load_problem();
     mod_clear();
     }
    }
   break;                   // all done
   }

 #ifdef MILPSolver_DEBUG
  check_status();
 #endif

 }  // end( MILPSolver::process_modifications )

/*--------------------------------------------------------------------------*/

bool MILPSolver::bounds_only( const Modification * mod )
{
 if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
  for( const auto & submod : gm->sub_Modifications() )
   if( ! bounds_only( submod.get() ) )
    return( false );
  return( true );
  }

 // what it says it changes of the model: the data of the Variable (bounds,
 // sign, fixing) and the sides of the Constraint at most; a physical
 // Modification that says nothing of the model is not read by this Solver
 const auto c = mod->changes();
 return( ( ! Modification::changes_integrality( c ) ) &&
         ( ! Modification::changes_structure( c ) ) &&
         ( ! Modification::changes_objective( c ) ) &&
         ( ( ! Modification::changes_constraints( c ) ) ||
           Modification::changes_only_sides( Modification::ModConcern(
                                   c & ~ Modification::eModVarData ) ) ) );

 }  // end( MILPSolver::bounds_only )

/*--------------------------------------------------------------------------*/

int MILPSolver::move_basis( std::vector< double > & cl ,
                            std::vector< double > & cu ,
                            std::vector< double > & rl ,
                            std::vector< double > & ru ,
                            double sgn , double inf , double ptol ,
                            double dtol ,
                            const std::function< bool(
                                           const std::vector< int > & ,
                                           const std::vector< double > & ,
                                           std::vector< double > & ) > &
                            column ,
                            const std::function< bool(
                                           std::vector< double > & ,
                                           std::vector< double > & ) > &
                            solve , double & value ,
                            std::vector< double > * x )
{
 auto & c = f_cert;
 const auto nc = c.col_value.size();
 const auto nr = c.row_value.size();
 if( ( ! c.ready ) || ( c.basic.size() != nr ) || ( cl.size() != nc ) ||
     ( cu.size() != nc ) || ( rl.size() != nr ) || ( ru.size() != nr ) )
  return( -1 );

 // the value of a nonbasic variable at its new bounds, NaN if the basis is
 // no longer dual feasible with it: the bound on the side of its status is
 // finite, and its dual value d has the sign of that side
 const double nan = std::numeric_limits< double >::quiet_NaN();
 auto at_bound = [ & ]( char st , double d , double l , double u ,
                        double v ) {
  if( l > u )
   return( nan );
  switch( st ) {
   case( BasisCert::kAtLower ):
    return( ( l > - inf ) && ( ( l == u ) || ( sgn * d >= - dtol ) ) ? l
                                                                    : nan );
   case( BasisCert::kAtUpper ):
    return( ( u < inf ) && ( ( l == u ) || ( sgn * d <= dtol ) ) ? u : nan );
   case( BasisCert::kFree ):
    return( ( l <= v ) && ( v <= u ) && ( std::abs( d ) <= dtol ) ? v
                                                                   : nan );
   default:
    return( nan );
   }
  };

 // the moves of the nonbasic variables, and the right-hand side of the
 // system that gives those of the basic ones
 std::vector< double > rhs( nr , 0 );
 std::vector< int > cmoved , rmoved;
 std::vector< double > cmove , rvalue;
 double dobj = 0;

 for( std::size_t j = 0 ; j < nc ; ++j ) {
  if( ( ( cl[ j ] == c.col_lower[ j ] ) && ( cu[ j ] == c.col_upper[ j ] ) )
      || ( c.col_status[ j ] == BasisCert::kBasic ) )
   continue;
  const double v = at_bound( c.col_status[ j ] , c.col_dual[ j ] , cl[ j ] ,
                             cu[ j ] , c.col_value[ j ] );
  if( std::isnan( v ) )
   return( 0 );
  if( v != c.col_value[ j ] ) {
   cmoved.push_back( int( j ) );
   cmove.push_back( v - c.col_value[ j ] );
   dobj += c.col_cost[ j ] * cmove.back();
   }
  }

 for( std::size_t i = 0 ; i < nr ; ++i ) {
  if( ( ( rl[ i ] == c.row_lower[ i ] ) && ( ru[ i ] == c.row_upper[ i ] ) )
      || ( c.row_status[ i ] == BasisCert::kBasic ) )
   continue;
  const double v = at_bound( c.row_status[ i ] , c.row_dual[ i ] , rl[ i ] ,
                             ru[ i ] , c.row_value[ i ] );
  if( std::isnan( v ) )
   return( 0 );
  if( v != c.row_value[ i ] ) {
   rmoved.push_back( int( i ) );
   rvalue.push_back( v );
   rhs[ i ] += v - c.row_value[ i ];
   }
  }

 if( ( ! cmoved.empty() ) && ( ! column( cmoved , cmove , rhs ) ) )
  return( -1 );

 std::vector< double > w( nr , 0 );
 if( std::any_of( rhs.begin() , rhs.end() ,
                  []( double r ) { return( r != 0 ); } ) &&
     ( ! solve( rhs , w ) ) )
  return( -1 );

 // the basic variables that move or whose bounds have changed, which have
 // to be within their bounds; the others are as the last solve left them
 std::vector< std::pair< int , double > > bvalue;
 bool feasible = true;
 for( std::size_t k = 0 ; k < nr ; ++k ) {
  const int var = c.basic[ k ];
  double v , l , u;
  bool changed;
  if( var >= 0 ) {
   v = c.col_value[ var ] + w[ k ];
   l = cl[ var ];
   u = cu[ var ];
   changed = ( l != c.col_lower[ var ] ) || ( u != c.col_upper[ var ] );
   dobj += c.col_cost[ var ] * w[ k ];
   }
  else {
   const int i = - var - 1;
   v = c.row_value[ i ] - w[ k ];
   l = rl[ i ];
   u = ru[ i ];
   changed = ( l != c.row_lower[ i ] ) || ( u != c.row_upper[ i ] );
   }
  if( ( w[ k ] == 0 ) && ( ! changed ) )
   continue;
  if( ( v < l - ptol ) || ( v > u + ptol ) )
   feasible = false;
  bvalue.emplace_back( var , v );
  }

 if( ! feasible ) {
  // the value of the basic solution is that of the dual solution of the
  // basis, which is still feasible
  value = c.obj + dobj;
  if( x ) {
   *x = c.col_value;
   for( std::size_t h = 0 ; h < cmoved.size() ; ++h )
    ( *x )[ cmoved[ h ] ] += cmove[ h ];
   for( const auto & [ var , v ] : bvalue )
    if( var >= 0 )
     ( *x )[ var ] = v;
   }
  return( 2 );
  }

 // still optimal: the new solution is the one kept
 for( std::size_t h = 0 ; h < cmoved.size() ; ++h )
  c.col_value[ cmoved[ h ] ] += cmove[ h ];
 for( std::size_t h = 0 ; h < rmoved.size() ; ++h )
  c.row_value[ rmoved[ h ] ] = rvalue[ h ];
 for( const auto & [ var , v ] : bvalue )
  if( var >= 0 )
   c.col_value[ var ] = v;
  else
   c.row_value[ - var - 1 ] = v;
 c.col_lower.swap( cl );
 c.col_upper.swap( cu );
 c.row_lower.swap( rl );
 c.row_upper.swap( ru );
 c.obj += dobj;
 return( 1 );

 }  // end( MILPSolver::move_basis )

/*--------------------------------------------------------------------------*/

bool MILPSolver::problem_bounds( std::size_t nc , std::size_t nr ,
                                 double inf , std::vector< double > & cl ,
                                 std::vector< double > & cu ,
                                 std::vector< double > & rl ,
                                 std::vector< double > & ru ) const
{
 // the bounds are read in the Block, since a back-end may have given back
 // the vectors of MILPSolver after loading [see clear_problem()]
 std::vector< ColVariable * > cols;
 std::vector< FRowConstraint * > rows;
 problem_columns_rows( cols , rows );
 if( ( cols.size() != nc ) || ( rows.size() != nr ) )
  return( false );

 auto cap = [ inf ]( double v ) {
  if( v >= Inf< double >() )
   return( inf );
  if( v <= - Inf< double >() )
   return( - inf );
  return( v );
  };

 cl.resize( nc );
 cu.resize( nc );
 for( std::size_t j = 0 ; j < nc ; ++j ) {
  auto bd = MILPSolver::get_problem_bounds( * cols[ j ] );
  fix_bounds( * cols[ j ] , bd );
  cl[ j ] = cap( bd[ 0 ] );
  cu[ j ] = cap( bd[ 1 ] );
  }

 rl.resize( nr );
 ru.resize( nr );
 for( std::size_t i = 0 ; i < nr ; ++i ) {
  double lo , hi;
  row_bounds( * rows[ i ] , lo , hi );
  rl[ i ] = cap( lo );
  ru[ i ] = cap( hi );
  }

 return( true );

 }  // end( MILPSolver::problem_bounds )

/*--------------------------------------------------------------------------*/

char MILPSolver::slack_row( double rho , double alpha , double sl ,
                            double su , double inf , char st , double & lo ,
                            double & hi )
{
 // r = rho - alpha s is smallest where s is at the bound on the side of
 // the sign of alpha, and largest at the other
 const double a = ( alpha > 0 ) ? su : sl;
 const double b = ( alpha > 0 ) ? sl : su;
 lo = ( std::abs( a ) >= inf ) ? - inf : rho - alpha * a;
 hi = ( std::abs( b ) >= inf ) ? inf : rho - alpha * b;

 if( alpha > 0 )
  switch( st ) {
   case( BasisCert::kAtLower ): return( BasisCert::kAtUpper );
   case( BasisCert::kAtUpper ): return( BasisCert::kAtLower );
   default: break;
   }
 return( st );

 }  // end( MILPSolver::slack_row )

/*--------------------------------------------------------------------------*/

bool MILPSolver::restricts_only( const Modification * mod )
{
 if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
  for( const auto & submod : gm->sub_Modifications() )
   if( ! restricts_only( submod.get() ) )
    return( false );
  return( true );
  }

 // what it says it changes of the model: anything of the Objective, and
 // of the rest what can only shrink the region and keeps the columns, the
 // coefficients and the integrality as they are; a physical Modification
 // is not read by this Solver, its abstract ones are
 const auto c = mod->changes();
 if( ( c & Modification::eModPhys ) || ( ! ( c & Modification::eModAbst ) ) )
  return( true );
 return( ( ! Modification::may_grow_region( c ) ) &&
         ( ! Modification::changes_integrality( c ) ) &&
         ( ! ( c & ( Modification::eModVarSet |
                     Modification::eModCnsCoef ) ) ) );

 }  // end( MILPSolver::restricts_only )

/*--------------------------------------------------------------------------*/

bool MILPSolver::outside_terms_change( const Modification * mod ) const
{
 if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
  for( const auto & submod : gm->sub_Modifications() )
   if( outside_terms_change( submod.get() ) )
    return( true );
  return( false );
  }

 // whether a Variable is not, and is not to be, a column, i.e., its Block
 // is not one of the problem; the last Block found to be one is remembered,
 // the Variable of a row being mostly of a few Block
 Block * last = nullptr;
 auto outside = [ this , & last ]( const Variable * v ) {
  auto b = v->get_Block();
  if( b == last )
   return( false );
  if( ! is_mine( b ) )
   return( true );
  last = b;
  return( false );
  };

 auto has_outside = [ & outside ]( const Function * f ) {
  if( f )
   for( Index k = 0 ; k < f->get_num_active_var() ; ++k )
    if( outside( f->get_active_var( k ) ) )
     return( true );
  return( false );
  };

 // a change of the sides of such a row
 if( auto cm = memo_cast< const ConstraintMod * >( mod ) ) {
  auto row = memo_cast< const FRowConstraint * >( cm->constraint() );
  return( row && f_out_fun.count( row->get_function() ) );
  }

 // a change of the Function of such a row or Objective
 if( auto fm = memo_cast< const FunctionMod * >( mod ) )
  return( f_out_fun.count( fm->function() ) > 0 );

 // a change of the Variable of such a row or Objective, or such a
 // Variable added to a row or to the Objective of the problem
 if( auto fvm = memo_cast< const FunctionModVars * >( mod ) ) {
  auto f = fvm->function();
  if( f_out_fun.count( f ) )
   return( true );
  if( ! fvm->added() )
   return( false );
  auto obs = f->get_Observer();
  if( auto row = memo_cast< const FRowConstraint * >( obs ) ) {
   if( ! is_mine( row->get_Block() ) )
    return( false );
   }
  else {
   auto obj = memo_cast< const FRealObjective * >( obs );
   if( ( ! obj ) || ( ! is_mine( obj->get_Block() ) ) ||
       is_objective_excluded( obj->get_Block() ) )
    return( false );
   }
  for( auto v : fvm->vars() )
   if( outside( v ) )
    return( true );
  return( false );
  }

 // rows having such Variable added, or removed
 if( auto tmod = memo_cast< const BlockModAdd< FRowConstraint > * >( mod ) ) {
  if( ! is_mine( tmod->get_Block() ) )
   return( false );
  for( auto row : tmod->added() )
   if( has_outside( row->get_function() ) )
    return( true );
  return( false );
  }

 if( auto tmod = memo_cast< const BlockModRmv< FRowConstraint > * >( mod ) ) {
  if( f_out_fun.empty() )
   return( false );
  for( const auto & row : tmod->removed() )
   if( f_out_fun.count( row.get_function() ) )
    return( true );
  return( false );
  }

 return( false );

 }  // end( MILPSolver::outside_terms_change )

/*--------------------------------------------------------------------------*/

bool MILPSolver::outside_changed( void ) const
{
 for( const auto & [ v , x ] : f_out_vars )
  if( v->get_value() != x )
   return( true );
 return( false );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::modification_in_place( const Modification * mod )
{
 if( memo_cast< const NBModification * >( mod ) )
  return( false );

 // what comes from a sub-Block to be ignored changes nothing
 if( is_excluded( const_cast< Block * >( mod->get_Block() ) ) )
  return( true );

 if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
  for( const auto & submod : gm->sub_Modifications() )
   if( ! modification_in_place( submod.get() ) )
    return( false );
  return( true );
  }

 // nor does a change of an Objective to be ignored, nor a
 // PolyhedralFunctionMod [see batch_leaf()]
 if( touches_excluded_objective( mod ) ||
     memo_cast< const PolyhedralFunctionMod * >( mod ) )
  return( true );

 // nor a change of a Function that is neither that of the Objective nor
 // that of a row, nor of a Constraint that is neither a bound nor a row
 auto fm = memo_cast< const FunctionMod * >( mod );
 auto fvm = memo_cast< const FunctionModVars * >( mod );
 const Function * f = fm ? fm->function() : ( fvm ? fvm->function()
                                                   : nullptr );
 const bool of_obj = f &&
  memo_cast< const Objective * >( f->get_Observer() );
 if( f && ( ! of_obj ) &&
     ( ! memo_cast< const FRowConstraint * >( f->get_Observer() ) ) )
  return( true );

 auto cm = memo_cast< const ConstraintMod * >( mod );
 auto bm = memo_cast< const OneVarConstraintMod * >( mod );
 auto row = cm ? memo_cast< const FRowConstraint * >( cm->constraint() )
               : nullptr;
 // a OneVarConstraint relaxed or enforced, which changes the bounds of its
 // column [see relaxed_bound_modification()]
 auto box = ( cm && ( ! bm ) ) ?
  memo_cast< const OneVarConstraint * >( cm->constraint() ) : nullptr;
 if( cm && ( ! bm ) && ( ! row ) && ( ! box ) &&
     ( ! memo_cast< const ConeConstraint * >( cm->constraint() ) ) )
  return( true );

 // nor any kind that MILPSolver does not act upon
 auto vm = memo_cast< const VariableMod * >( mod );
 auto om = memo_cast< const ObjectiveMod * >( mod );
 if( ( ! f ) && ( ! cm ) && ( ! vm ) && ( ! om ) &&
     ( ! memo_cast< const BlockWeightMod * >( mod ) ) &&
     ( ! memo_cast< const BlockModAD * >( mod ) ) )
  return( true );

 if( ! updates_in_place() )
  return( false );

 // the sense of the Objective, the same in all the Block that have a say
 // on it [see load_problem()]
 if( om ) {
  int sns = 0;
  for( auto qb : v_BFS ) {
   if( is_objective_excluded( qb ) )
    continue;
   int sb = 0;
   switch( qb->get_objective_sense() ) {
    case( Objective::eMax ): sb = -1; break;
    case( Objective::eMin ): sb = 1;
    }
   if( ! sb )
    continue;
   if( sns && ( sb != sns ) )  // mixed, which load_problem() rejects
    return( false );
   sns = sb;
   }
  if( ! sns )
   sns = 1;
  if( sns != objsense ) {
   objsense = sns;
   f_changed |= kSense;
   }
  return( true );
  }

 // the bounds of a column, which a VariableMod changes as well when it
 // fixes or frees the Variable; the integrality of a column changes the
 // problem, unless it is relaxed
 auto bounds = [ this ]( const Variable * v ) {
  auto var = memo_cast< const ColVariable * >( v );
  const int j = var ? index_of_variable( var ) : -1;
  if( ( j < 0 ) || ( j >= numcols ) )
   return( false );
  read_column_bounds( *var , j );
  f_changed |= kBounds;
  return( true );
  };

 if( vm ) {
  if( ( ! relax_int_vars ) &&
      ( ColVariable::is_integer( vm->old_state() ) ||
        ColVariable::is_integer( vm->new_state() ) ) )
   return( false );
  return( bounds( vm->variable() ) );
  }

 if( bm )
  return( bounds( static_cast< const OneVarConstraint * >(
				   bm->constraint() )->get_active_var( 0 ) ) );

 if( box )
  return( bounds( box->get_active_var( 0 ) ) );

 // the sides of a linear row
 if( row ) {
  if( row->get_function() &&
      ( ! memo_cast< const LinearFunction * >( row->get_function() ) ) )
   return( false );
  const int i = index_of_constraint( row );
  if( ( i < 0 ) || ( i >= numrows ) )
   return( false );
  read_row_sides( *row , i );
  f_changed |= kSides;
  return( true );
  }

 // the linear part of the Objective, by the differences that the
 // C05FunctionModLin carries, since a column may be in many Objective,
 // and its constant, by the shift of a C05FunctionMod of nothing else
 if( fm && of_obj &&
     ( memo_cast< const LinearFunction * >( f ) ||
       memo_cast< const DQuadFunction * >( f ) ) ) {
  const double w = objective_weight( f );
  if( auto modl = memo_cast< const C05FunctionModLin * >( fm ) ) {
   for( Index k = 0 ; k < modl->vars().size() ; ++k ) {
    auto var = memo_cast< const ColVariable * >( modl->vars()[ k ] );
    const int j = var ? index_of_variable( var ) : -1;
    if( ( j < 0 ) || ( j >= numcols ) )
     return( false );
    objective[ j ] += w * modl->delta()[ k ];
    }
   f_changed |= kObj;
   return( true );
   }

  if( ( typeid( *fm ) == typeid( C05FunctionMod ) ) &&
      ( static_cast< const C05FunctionMod * >( fm )->type() ==
	C05FunctionMod::NothingChanged ) && std::isfinite( fm->shift() ) ) {
   constant_value += w * fm->shift();
   return( true );
   }
  }

 // anything else changes the structure, the matrix or the quadratic part
 return( false );

 }  // end( MILPSolver::modification_in_place )

/*--------------------------------------------------------------------------*/

void MILPSolver::guts_of_process_modifications( const p_Mod mod )
{
 // silently drop Modification originating from a sub-Block the user has
 // asked to ignore via Solver::set_excluded_blocks(): is_excluded() walks
 // get_f_Block() chain of mod->get_Block(), so a Modification born deep
 // inside the excluded sub-tree is filtered out at any depth
 if( is_excluded( const_cast< Block * >( mod->get_Block() ) ) )
  return;

 // for a GroupModification, first ask whether the whole of it is one single
 // operation of the back-end [see process_group_modification()]; only if it
 // is not, re-dispatch itself to all the sub-Modification
 if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
  // DEBUG_LOG( "GroupModification containing:" << std::endl );
  // a group touching an Objective to be ignored is never one operation,
  // since its pieces about that Objective are dropped below
  if( ( ! touches_excluded_objective( gm ) ) &&
      process_group_modification( gm ) )
   return;
  for( const auto & submod : gm->sub_Modifications() )
   guts_of_process_modifications( submod.get() );
  return;
  }

 // the Modification of an Objective to be ignored are not about the model
 if( touches_excluded_objective( mod ) )
  return;

 // a change of a row whose Function is not a LinearFunction, of the
 // Function or, for most back-ends, of the sides, is not made in place
 // [see nonlinear_row_sides_in_place()]: the problem is loaded again
 auto nonlinear_row = []( const Constraint * con ) {
  auto row = memo_cast< const FRowConstraint * >( con );
  return( row && row->get_function() &&
	  ( ! memo_cast< const LinearFunction * >( row->get_function() ) ) );
  };

 if( auto fm = memo_cast< const FunctionMod * >( mod ) )
  if( ( ! is_of( fm->function() ) ) && nonlinear_row(
	   memo_cast< const Constraint * >(
	     fm->function()->get_Observer() ) ) ) {
   f_reset = true;
   return;
   }

 if( auto fvm = memo_cast< const FunctionModVars * >( mod ) )
  if( ( ! is_of( fvm->function() ) ) && nonlinear_row(
	  memo_cast< const Constraint * >(
	    fvm->function()->get_Observer() ) ) ) {
   f_reset = true;
   return;
   }

 if( auto cm = memo_cast< const ConstraintMod * >( mod ) )
  if( ( ! nonlinear_row_sides_in_place() ) &&
      nonlinear_row( cm->constraint() ) ) {
   f_reset = true;
   return;
   }

 // a back-end that reloads in place [see updates_structure_in_place()]
 // has its data changed as without it [see modification_in_place()], and
 // its structure by the methods below: the rows and the columns added or
 // removed, the Variable added to a row or to the Objective and the
 // coefficients of a row
 if( f_in_place_structure && ( ! memo_cast< const BlockModAD * >( mod ) ) &&
     ( ! memo_cast< const FunctionModVars * >( mod ) ) ) {
  auto fm = memo_cast< const FunctionMod * >( mod );

  // the linear and quadratic coefficients of a DQuadFunction of the
  // Objective changed by their differences, which modification_in_place()
  // does not take, its other back-ends not reading kQuad
  if( fm && is_of( fm->function() ) &&
      memo_cast< const DQuadFunction * >( fm->function() ) ) {
   auto deltas = [ & ]( const auto & vars , const auto & delta ) {
    if( vars.size() != delta.size() ) {
     f_reset = true;
     return;
     }
    const double w = objective_weight( fm->function() );
    for( Index k = 0 ; k < vars.size() ; ++k ) {
     const int j = index_of_variable(
		    static_cast< const ColVariable * >( vars[ k ] ) );
     if( j == Inf< int >() ) {  // not a column [see outside_terms_change()]
      f_reset = true;
      return;
      }
     objective[ j ] += w * delta[ k ].first;
     q_objective[ j ] += w * delta[ k ].second;
     }
    f_changed |= kObj | kQuad;
    };
   if( auto dq = memo_cast< const DQuadFunctionModRngd * >( fm ) ) {
    deltas( dq->vars() , dq->delta() );
    return;
    }
   if( auto dq = memo_cast< const DQuadFunctionModSbst * >( fm ) ) {
    deltas( dq->vars() , dq->delta() );
    return;
    }
   }

  if( ( ! fm ) || is_of( fm->function() ) ||
      ( ! memo_cast< const FRowConstraint * >(
				 fm->function()->get_Observer() ) ) ) {
   if( ! modification_in_place( mod ) )
    f_reset = true;
   return;
   }
  }

 // a change, a relaxation or an enforcement of a ConeConstraint is only
 // recorded, its data being read at the end of the queue
 if( auto cm = memo_cast< const ConstraintMod * >( mod ) )
  if( auto cone = memo_cast< const ConeConstraint * >( cm->constraint() ) ) {
   cone_modification( cone );
   return;
   }

 // for all other Modification, dispatch the appropriate virtual method
 if( auto vm = memo_cast< const VariableMod * >( mod ) ) {
  var_modification( vm );
  return;
  }

 if( auto om = memo_cast< const ObjectiveMod * >( mod ) ) {
  objective_modification( om );
  return;
  }

 if( auto bm = memo_cast< const OneVarConstraintMod * >( mod ) ) {
  bound_modification( bm );
  return;
  }

 if( auto cm = memo_cast< const ConstraintMod * >( mod ) )
  if( auto box = memo_cast< OneVarConstraint * >( cm->constraint() ) ) {
   relaxed_bound_modification( box );
   return;
   }

 // whether the row has its lhs above its rhs is followed here, for the
 // back-ends that read the change on their own as well
 if( auto tmod = memo_cast< const RowConstraintMod * >( mod ) ) {
  if( auto con = memo_cast< const FRowConstraint * >( tmod->constraint() ) )
   track_inverted_row( con );
  const_modification( tmod );
  return;
  }

 if( auto cm = memo_cast< const ConstraintMod * >( mod ) ) {
  if( auto con = memo_cast< const FRowConstraint * >( cm->constraint() ) )
   track_inverted_row( con );
  const_modification( cm );
  return;
  }

 if( auto fm = memo_cast< const FunctionMod * >( mod ) ) {
  if( is_of( fm->function() ) )
   objective_function_modification( fm );
  else
   constraint_function_modification( fm );
  return;
  }

 if( auto fvm = memo_cast< const FunctionModVars * >( mod ) ) {
  if( is_of( fvm->function() ) )
   objective_fvars_modification( fvm );
  else
   constraint_fvars_modification( fvm );
  return;
  }

 if( auto dm = memo_cast< const BlockModAD * >( mod ) )
  dynamic_modification( dm );

 // PolyhedralFunctionMod (Addd / Rngd / Sbst) is intentionally not handled
 // here: the PolyhedralFunctionBlock owning the PolyhedralFunction reacts
 // to it inside its own add_Modification() and re-emits the equivalent
 // BlockModAdd<ColVariable> / BlockModRmv<ColVariable> /
 // BlockModAdd<FRowConstraint> + FunctionModVars{Addd,Rngd,Sbst} on the
 // affected obj_lf / normcns_lf / coupling[j] LinearFunctions, all of
 // which are picked up by the dispatch above. The PFB-level mod itself
 // is therefore safely ignored at the solver level
 // any other Modification is ignored

 }  // end( MILPSolver::guts_of_process_modifications )

/*--------------------------------------------------------------------------*/

bool MILPSolver::read_column_group(
                      const std::vector< Variable * > & vars ,
                      const std::vector< const GroupModification * > & gmods ,
                      std::vector< const FRowConstraint * > & econs ,
                      std::vector< Index > & evars ,
                      std::vector< double > & evals ,
                      std::vector< double > & cost ,
                      std::vector< double > * qcost )
{
 std::vector< const FRowConstraint * > cns;
 std::vector< Index > pos;
 std::vector< double > val;
 std::vector< double > cst( vars.size() , 0 );
 std::vector< double > qcst( qcost ? vars.size() : 0 , 0 );

 // each group is read on its own, its Variable being those of its own in
 // vars, from off on
 Index off = 0;

 for( auto gmod : gmods ) {
  auto vgm = memo_cast< const VariableGroupMod * >( gmod );
  if( ! vgm )
   return( false );
  const auto & gvars = vgm->vars();
  if( off + gvars.size() > vars.size() )
   throw( std::logic_error( "MILPSolver::read_column_group: the groups "
                            "have more Variable than vars" ) );

  // where a Variable of the group sits in vars, and Inf for any other one:
  // a group of many columns is looked up by hash rather than by a scan
  std::unordered_map< const Variable * , Index > where;
  if( gvars.size() > 16 ) {
   where.reserve( gvars.size() );
   for( Index i = 0 ; i < gvars.size() ; ++i )
    where.emplace( gvars[ i ] , off + i );
   }
  auto pos_of = [ & gvars , & where , off ]( const Variable * var ) -> Index {
   if( ! where.empty() ) {
    auto it = where.find( var );
    return( it == where.end() ? Inf< Index >() : it->second );
    }
   for( Index i = 0 ; i < gvars.size() ; ++i )
    if( gvars[ i ] == var )
     return( off + i );
   return( Inf< Index >() );
   };

  for( const auto & submod : gmod->sub_Modifications() ) {
   auto fvm = memo_cast< const FunctionModVars * >( submod.get() );
   if( ! fvm )  // the Variable coming in, which vars already says
    continue;

   if( ! fvm->added() )  // a removal inside an addition is not a column
    return( false );

   // the cost the column is born with in a DQuadFunction in the Objective,
   // linear and quadratic, as in the linear case below
   if( auto modq = memo_cast< const DQuadFunctionModVarsAddd * >( fvm ) ;
       qcost && modq &&
       memo_cast< const Objective * >( fvm->function()->get_Observer() ) ) {
    if( modq->coeff().size() != fvm->vars().size() )
     return( false );
    const double w = objective_weight( fvm->function() );
    for( Index i = 0 ; i < fvm->vars().size() ; ++i ) {
     auto p = pos_of( fvm->vars()[ i ] );
     if( p == Inf< Index >() )
      return( false );
     cst[ p ] += w * modq->coeff()[ i ].first;
     qcst[ p ] += w * modq->coeff()[ i ].second;
     }
    continue;
    }

   auto lf = memo_cast< const LinearFunction * >( fvm->function() );
   if( ! lf )  // a column of something that is not linear is not a column
    return( false );

   auto obs = lf->get_Observer();

   if( memo_cast< const Objective * >( obs ) ) {
    auto modl = memo_cast< const LinearFunctionModVarsAddd * >( fvm );
    if( ! modl )
     return( false );

    // the cost the column is born with, which the Modification carries even
    // if a later one has taken the Variable out of the Function again, as
    // it is applied one by one; it is scaled by the weight of the Objective
    const double w = objective_weight( lf );
    for( Index i = 0 ; i < fvm->vars().size() ; ++i ) {
     auto p = pos_of( fvm->vars()[ i ] );
     if( p == Inf< Index >() )  // a column that was there already, whose cost
      return( false );          // would have to be read back from the model
     cst[ p ] += w * modl->coeff()[ i ];
     }
    continue;
    }

   auto con = memo_cast< const FRowConstraint * >( obs );
   if( ! con )  // a Function of something this Solver does not have
    continue;

   // where each Variable sits in the row, by hash when they are many, rather
   // than by a search of the row for each [see added_position()]; the
   // last occurrence of a Variable is the one kept, as there
   std::unordered_map< const Variable * , Index > in_row;
   const auto & vp = lf->get_v_var();
   if( fvm->vars().size() > 16 ) {
    in_row.reserve( vp.size() );
    for( Index k = 0 ; k < vp.size() ; ++k )
     in_row[ vp[ k ].first ] = k;
    }

   for( auto v : fvm->vars() ) {
    auto var = static_cast< const ColVariable * >( v );
    auto p = pos_of( var );
    if( p == Inf< Index >() )  // as above, a column that was there already
     return( false );
    cns.push_back( con );
    pos.push_back( p );
    Index k = Inf< Index >();
    if( in_row.empty() )
     k = added_position( *lf , var );
    else
     if( auto it = in_row.find( var ) ; it != in_row.end() )
      k = it->second;
    val.push_back( k < vp.size() ?
                   vp[ k ].second * constraints_weight( var , con ) : 0 );
    }
   }

  off += gvars.size();
  }

 econs = std::move( cns );
 evars = std::move( pos );
 evals = std::move( val );
 cost = std::move( cst );
 if( qcost )
  *qcost = std::move( qcst );

 return( true );

 }  // end( MILPSolver::read_column_group )

/*--------------------------------------------------------------------------*/

bool MILPSolver::add_columns( const std::vector< Variable * > & vars ,
                 const std::vector< const GroupModification * > & gmods )
{
 // with the matrix kept up to date, for a back-end that reloads in place
 // or for MILPSolver used alone, the columns come with their costs, and
 // their entries in the rows that were there wait for the end of the queue
 // as those of constraint_fvars_modification() do
 if( ( ! structure_tracked() ) ||
     ( ( ! f_in_place_structure ) && reload_on_modification() ) )
  return( false );

 std::vector< const FRowConstraint * > econs;
 std::vector< Index > evars;
 std::vector< double > evals;
 std::vector< double > cost , qcost;

 if( ! read_column_group( vars , gmods , econs , evars , evals , cost ,
                          & qcost ) )
  return( false );

 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );

 add_dynamic_variables( cvars );

 std::vector< int > vidx( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  if( ( vidx[ i ] = index_of_variable( cvars[ i ] ) ) == Inf< int >() ) {
   f_reset = true;
   return( true );
   }

 for( Index e = 0 ; e < econs.size() ; ++e ) {
  const int row = index_of_constraint( econs[ e ] );
  if( ( row == Inf< int >() ) ||  // not a row of the problem, e.g., of the
      ( row >= f_alive_rows ) )   // pool, or one added in this queue
   continue;
  f_pend_ents.push_back( { row , vidx[ evars[ e ] ] , evals[ e ] } );
  f_changed |= kRows;
  }

 // a quadratic cost needs a quadratic Objective, which has its vector
 bool quad = false;
 for( Index i = 0 ; i < vars.size() ; ++i ) {
  objective[ vidx[ i ] ] += cost[ i ];
  if( qcost[ i ] != 0 ) {
   if( q_objective.size() != objective.size() ) {
    f_reset = true;
    return( true );
    }
   q_objective[ vidx[ i ] ] += qcost[ i ];
   quad = true;
   }
  }

 f_changed |= kObj | ( quad ? kQuad : 0 );
 return( true );

 }  // end( MILPSolver::add_columns )

/*--------------------------------------------------------------------------*/

bool MILPSolver::remove_columns( const std::vector< Variable * > & vars ,
                                 const GroupModification * gmod )
{
 // with the matrix kept up to date, for a back-end that reloads in place
 // or for MILPSolver used alone, the columns go with their entries and
 // their costs, which are all the coefficients that the group changes
 if( ( ! structure_tracked() ) ||
     ( ( ! f_in_place_structure ) && reload_on_modification() ) )
  return( false );

 std::vector< const ColVariable * > cols;
 cols.reserve( vars.size() );
 for( auto v : vars ) {
  auto var = memo_cast< const ColVariable * >( v );
  if( ( ! var ) || ( index_of_dynamic_variable( var ) == Inf< int >() ) )
   return( false );
  cols.push_back( var );
  }

 remove_dynamic_variables( cols );
 return( true );

 }  // end( MILPSolver::remove_columns )

/*--------------------------------------------------------------------------*/

MILPSolver::Index MILPSolver::added_position( const LinearFunction & lf ,
                                             const Variable * var ) const
{
 const auto & vp = lf.get_v_var();
 auto & at = f_added_at[ & lf ];
 if( ( at < vp.size() ) && ( at + 1 < vp.size() ) &&
     ( vp[ at + 1 ].first == var ) )
  return( ++at );
 for( auto k = vp.size() ; k-- ; )
  if( vp[ k ].first == var )
   return( at = k );
 return( Inf< Index >() );
 }

/*--------------------------------------------------------------------------*/

const VariableGroupMod * MILPSolver::column_group(
					 const GroupModification * gmod ) const
{
 auto vgm = memo_cast< const VariableGroupMod * >( gmod );
 if( ( ! vgm ) || vgm->vars().empty() )
  return( nullptr );

 // a group is executed whole only if it contains nothing but the cascade
 // that the column operation subsumes, i.e. the Variable appearing or
 // disappearing and the coefficients that go with them: anything else in
 // there, a nested group included, is dealt with one Modification at a time
 int nstruct = 0;
 for( const auto & submod : gmod->sub_Modifications() ) {
  auto psub = submod.get();
  if( auto ad = memo_cast< const BlockModAD * >( psub ) ) {
   // the ConeConstraint added or removed are not columns: the group goes
   // one Modification at a time, so that dynamic_modification() sees them
   if( is_cone_mod( ad ) )
    return( nullptr );
   ++nstruct;
   }
  else
   if( ! memo_cast< const FunctionModVars * >( psub ) )
    return( nullptr );
  if( is_excluded( const_cast< Block * >( psub->get_Block() ) ) )
   return( nullptr );
  }

 // without the Variable coming or going this is not a column operation, the
 // type of the group notwithstanding
 return( nstruct ? vgm : nullptr );

 }  // end( MILPSolver::column_group )

/*--------------------------------------------------------------------------*/

bool MILPSolver::process_group_modification( const GroupModification * gmod )
{
 // the shape a group declares: the column, said by the type of the group
 // [see VariableGroupMod in Modification.h]
 if( auto g = memo_cast< const VariableGroupMod * >( gmod ) ;
     g && ( ! g->vars().empty() ) ) {
  auto vgm = column_group( gmod );
  if( ! vgm )
   return( false );

  if( vgm->type() == VariableGroupMod::VariableAdded )
   return( add_columns( vgm->vars() , { gmod } ) );

  if( vgm->type() == VariableGroupMod::VariableDeleted )
   return( remove_columns( vgm->vars() , gmod ) );

  return( false );
  }

 // the shapes a group need not declare, being recognisable from what it
 // holds: changes of the linear coefficients, changes of the bounds of the
 // columns and changes of the sides of the rows. A real cascade mixes them,
 // one datum of a :Block being a coefficient here and a right-hand side
 // there, so each kind is batched on its own and the order inside each of
 // them is kept; between one kind and another there is no order to keep,
 // they being different attributes of the model.
 //
 // A group may hold other groups [see Modification.h], and their leaves
 // belong to the same batch as the others: the tree is walked in the order
 // the Modification were issued, which is what makes a coefficient written
 // twice end up with the value written last. Anything that is not one of
 // the three kinds, a structural change or a group that declares a shape of
 // its own, closes the batch: what has been collected so far is executed,
 // then that Modification is dealt with on its own, then a new batch starts,
 // since only that keeps the order between a change of a datum and a change
 // of the structure the datum lives in
 // the batches are those of the Solver, empty here [see batch_leaf()]
 std::function< void( const GroupModification * ) > walk =
  [ & ]( const GroupModification * grp ) {
   for( const auto & submod : grp->sub_Modifications() ) {
    auto psub = submod.get();

    // a Modification of a sub-Block the user has asked to ignore is
    // dropped, exactly as it is when it arrives alone
    if( is_excluded( const_cast< Block * >( psub->get_Block() ) ) )
     continue;

    if( auto sgrp = memo_cast< const GroupModification * >( psub ) ) {
     // a group that declares a shape of its own is asked whole, and what
     // is collected goes out first, the shape being free to change the
     // structure the collected changes are about
     if( memo_cast< const VariableGroupMod * >( sgrp ) ) {
      flush_batch();
      guts_of_process_modifications( const_cast< Modification * >( psub ) );
      }
     else
      walk( sgrp );  // a plain group: its leaves are leaves of this one

     continue;
     }

    if( batch_leaf( psub ) )
     continue;

    // anything else closes the batch and goes on its own
    flush_batch();
    guts_of_process_modifications( const_cast< Modification * >( psub ) );
    }
   };

 walk( gmod );
 flush_batch();

 return( true );

 }  // end( MILPSolver::process_group_modification )

/*--------------------------------------------------------------------------*/

bool MILPSolver::batch_leaf( const Modification * mod )
{
 /* A Modification this Solver does not act upon changes nothing in the
  * model, hence it does not close the batch either: a PolyhedralFunctionMod
  * is one, the PolyhedralFunctionBlock that owns the PolyhedralFunction
  * answering it with the equivalent changes of the abstract representation,
  * which are the ones collected here [see guts_of_process_modifications()].
  * Were it to close the batch, the cascade of a whole bundle of cuts would
  * come out one cut at a time, since the two alternate. */
 if( memo_cast< const PolyhedralFunctionMod * >( mod ) )
  return( true );

 if( auto fm = memo_cast< const C05FunctionModLin * >( mod ) ) {
  f_bfmods.push_back( fm );
  return( true );
  }

 /* A bound is a OneVarConstraint, hence it is asked for before the rows.
  * Fixing a Variable changes the bounds of its column just like this does,
  * so the two batches are not independent: whichever of the two comes goes
  * out before the other one starts, which keeps between them the order they
  * were issued in. */
 if( auto bm = memo_cast< const OneVarConstraintMod * >( mod ) ) {
  flush_variables();
  f_bbmods.push_back( bm );
  return( true );
  }

 if( auto vm = memo_cast< const VariableMod * >( mod ) ) {
  flush_bounds();
  f_bvmods.push_back( vm );
  return( true );
  }

 // the sides of a row that is not linear are not changed in place by most
 // back-ends [see nonlinear_row_sides_in_place()]: such a change goes on
 // its own, which reloads the problem
 if( auto rm = memo_cast< const RowConstraintMod * >( mod ) ) {
  if( ! nonlinear_row_sides_in_place() )
   if( auto row = memo_cast< const FRowConstraint * >( rm->constraint() ) ;
       row && row->get_function() &&
       ( ! memo_cast< const LinearFunction * >( row->get_function() ) ) )
    return( false );
  f_brmods.push_back( rm );
  return( true );
  }

 return( false );

 }  // end( MILPSolver::batch_leaf )

/*--------------------------------------------------------------------------*/

bool MILPSolver::batch_rows( const Modification * mod )
{
 auto tmod = memo_cast< const BlockModAdd< FRowConstraint > * >( mod );
 if( ! tmod )
  return( false );

 // a row that is not linear goes on its own [see dynamic_modification()]
 for( auto * i : tmod->added() )
  if( ! memo_cast< const LinearFunction * >( i->get_function() ) )
   return( false );

 flush_columns();
 flush_batch();
 for( auto * i : tmod->added() )
  if( m_cut_pool.empty() || ( ! m_cut_pool.count( i ) ) )
   f_brows.push_back( i );  // the rows of the pool are not rows of the model

 return( true );

 }  // end( MILPSolver::batch_rows )

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_rows( void )
{
 flush_removals();
 if( f_brows.empty() )
  return;

 auto rows = std::move( f_brows );
 f_brows.clear();
 if( rows.size() == 1 )
  add_dynamic_constraint( rows.front() );
 else
  add_dynamic_constraints( rows );

 }  // end( MILPSolver::flush_rows )

/*--------------------------------------------------------------------------*/

bool MILPSolver::batch_removals( const Modification * mod )
{
 auto tmod = memo_cast< const BlockModRmv< FRowConstraint > * >( mod );
 if( ! tmod )
  return( false );

 // the other batches are empty while this one is open [see flush_rows()]
 if( f_brmv.empty() && ( ! f_brmv_nquad ) ) {
  flush_columns();
  flush_rows();
  flush_batch();
  }

 // as dynamic_modification() does with a Modification alone
 for( const auto & i : tmod->removed() ) {
  if( is_quad_function( i.get_function() ) )  // counted as by
   ++f_brmv_nquad;                             // load_problem()
  if( ! erase_from_cut_pool( & i ) )  // a row of the pool is not in the
   f_brmv.push_back( & i );           // model
  }

 return( true );

 }  // end( MILPSolver::batch_removals )

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_removals( void )
{
 if( f_brmv.empty() && ( ! f_brmv_nquad ) )
  return;

 auto rows = std::move( f_brmv );
 f_brmv.clear();
 const int nquad = f_brmv_nquad;
 f_brmv_nquad = 0;
 remove_dynamic_constraints( rows );
 numquadrows -= nquad;

 }  // end( MILPSolver::flush_removals )

/*--------------------------------------------------------------------------*/

bool MILPSolver::batch_columns( const Modification * mod )
{
 auto gmod = memo_cast< const GroupModification * >( mod );
 if( ! gmod )
  return( false );

 auto vgm = column_group( gmod );
 if( ( ! vgm ) || ( vgm->type() != VariableGroupMod::VariableAdded ) )
  return( false );

 flush_rows();
 flush_batch();
 f_bcols.push_back( gmod );
 f_bcvars.insert( f_bcvars.end() , vgm->vars().begin() , vgm->vars().end() );

 return( true );

 }  // end( MILPSolver::batch_columns )

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_columns( void )
{
 flush_removals();
 if( f_bcols.empty() )
  return;

 auto gmods = std::move( f_bcols );
 auto vars = std::move( f_bcvars );
 f_bcols.clear();
 f_bcvars.clear();

 if( add_columns( vars , gmods ) )
  return;

 // the back-end does not take them together: each group goes on its own,
 // as it does when it comes alone
 for( auto gmod : gmods )
  if( ! f_reset )
   guts_of_process_modifications( const_cast< GroupModification * >( gmod ) );

 }  // end( MILPSolver::flush_columns )

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_bounds( void )
{
 if( f_bbmods.empty() )
  return;
 if( ! change_bounds( f_bbmods ) )
  for( auto mod : f_bbmods )
   guts_of_process_modifications( const_cast< OneVarConstraintMod * >( mod ) );
 f_bbmods.clear();
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_variables( void )
{
 if( f_bvmods.empty() )
  return;
 if( ! change_variables( f_bvmods ) )
  for( auto mod : f_bvmods )
   guts_of_process_modifications( const_cast< VariableMod * >( mod ) );
 f_bvmods.clear();
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_batch( void )
{
 flush_removals();

 // each kind in one operation if the back-end can, one Modification at a
 // time if it cannot; the vectors are taken out first, as the one by one
 // path may get here again through a group
 if( ! f_bfmods.empty() ) {
  auto fmods = std::move( f_bfmods );
  f_bfmods.clear();
  if( ! change_coefficients( fmods ) )
   for( auto mod : fmods )
    guts_of_process_modifications( const_cast< FunctionMod * >( mod ) );
  }

 flush_bounds();

 if( ! f_brmods.empty() ) {
  auto rmods = std::move( f_brmods );
  f_brmods.clear();
  for( auto mod : rmods )  // as guts_of_process_modifications() does
   if( auto con = memo_cast< const FRowConstraint * >( mod->constraint() ) )
    track_inverted_row( con );
  if( ! change_sides( rmods ) )
   for( auto mod : rmods )
    guts_of_process_modifications( const_cast< RowConstraintMod * >( mod ) );
  }

 flush_variables();

 }  // end( MILPSolver::flush_batch )

/*--------------------------------------------------------------------------*/

void MILPSolver::for_each_row_addition( const Modification * mod ,
 const std::function< void( const BlockModAdd< FRowConstraint > * ) > & f )
{
 if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
  for( const auto & submod : gm->sub_Modifications() )
   for_each_row_addition( submod.get() , f );
  return;
  }

 if( auto tmod = memo_cast< const BlockModAdd< FRowConstraint > * >( mod ) )
  f( tmod );

 }  // end( MILPSolver::for_each_row_addition )

/*--------------------------------------------------------------------------*/

void MILPSolver::separate_in_callback( Configuration * cfg ,
                          std::vector< const FRowConstraint * > & rows )
{
 // the Block is lock()-ed, hence all the Modification after the current
 // last one are those that it issues in generate_dynamic_constraints();
 // they are those after the mark taken before [see Solver::mods_after()],
 // read in one step under the active lock of the queue, since
 // add_Modification() may come from any thread, an NBModification that
 // clears the queue included, and not while the Modification are issued,
 // which take the lock themselves
 const auto mark = mod_back();

 f_Block->generate_dynamic_constraints( cfg );

 const auto issued = mods_after( mark );

 for( const auto & mod : issued )
  for_each_row_addition( mod.get() ,
   [ this , & rows ]( const BlockModAdd< FRowConstraint > * tmod ) {
    // the rows of an excluded sub-Block are not rows of this model
    if( is_excluded( const_cast< Block * >( tmod->get_Block() ) ) )
     return;
    for( auto con : tmod->added() )
     rows.push_back( con );
    } );

 // the set of Variable a row is written on, as an index
 auto support = [ this ]( const FRowConstraint * con ) -> Index {
  std::vector< const Variable * > vars;
  if( auto lf = memo_cast< const LinearFunction * >( con->get_function() ) )
   for( const auto & el : lf->get_v_var() )
    vars.push_back( el.first );
  std::sort( vars.begin() , vars.end() );
  Index k = m_cut_supports.size();
  return( m_cut_supports.try_emplace( std::move( vars ) , k ).first->second );
  };

 const Index nnew = rows.size();
 std::vector< Index > new_support( nnew );
 for( Index i = 0 ; i < nnew ; ++i )
  new_support[ i ] = support( rows[ i ] );

 // the most violated row of the pool on each set of Variable that no new
 // row is written on, if any is violated
 if( ! v_cut_pool.empty() ) {
  const Index ns = m_cut_supports.size();
  std::vector< char > taken( ns , 0 );
  for( auto s : new_support )
   taken[ s ] = 1;

  std::vector< double > best( ns , 0 );
  std::vector< Index > who( ns , Inf< Index >() );
  for( Index i = 0 ; i < v_cut_pool.size() ; ++i ) {
   const auto s = v_cut_support[ i ];
   if( taken[ s ] )
    continue;

   const auto con = v_cut_pool[ i ];
   double act = 0;
   double size = 1;
   if( auto lf = memo_cast< const LinearFunction * >(
                                                    con->get_function() ) )
    for( const auto & el : lf->get_v_var() ) {
     const double v = el.second * constraints_weight( el.first , con ) *
                      el.first->get_value();
     act += v;
     size += std::abs( v );
     }

   // the violation, relative to the size of the terms
   const double viol = std::max( con->get_lhs() - act ,
                                 act - con->get_rhs() ) / size;
   if( ( viol > 1e-9 ) && ( viol > best[ s ] ) ) {
    best[ s ] = viol;
    who[ s ] = i;
    }
   }

  for( Index s = 0 ; s < ns ; ++s )
   if( who[ s ] != Inf< Index >() )
    rows.push_back( v_cut_pool[ who[ s ] ] );
  }

 // the new rows join the pool
 for( Index i = 0 ; i < nnew ; ++i )
  if( m_cut_pool.try_emplace( rows[ i ] , v_cut_pool.size() ).second ) {
   v_cut_pool.push_back( rows[ i ] );
   v_cut_support.push_back( new_support[ i ] );
   }

 }  // end( MILPSolver::separate_in_callback )

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_cut_pool( void )
{
 if( v_cut_pool.empty() )
  return;

 auto rows = std::move( v_cut_pool );
 clear_cut_pool();
 add_dynamic_constraints( rows );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::clear_cut_pool( void )
{
 v_cut_pool.clear();
 v_cut_support.clear();
 m_cut_pool.clear();
 m_cut_supports.clear();
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::erase_from_cut_pool( const FRowConstraint * con )
{
 auto it = m_cut_pool.find( con );
 if( it == m_cut_pool.end() )
  return( false );

 // the last row of the pool takes the place of the one leaving it
 const Index i = it->second;
 m_cut_pool.erase( it );
 if( i + 1 < v_cut_pool.size() ) {
  v_cut_pool[ i ] = v_cut_pool.back();
  v_cut_support[ i ] = v_cut_support.back();
  m_cut_pool[ v_cut_pool[ i ] ] = i;
  }
 v_cut_pool.pop_back();
 v_cut_support.pop_back();

 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::is_of( Function * f )
{
 return( memo_cast< Objective * >( f->get_Observer() ) );
 }

/*--------------------------------------------------------------------------*/

bool MILPSolver::touches_excluded_objective( const Modification * mod ) const
{
 if( get_excluded_objectives().empty() )
  return( false );

 if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
  for( const auto & submod : gm->sub_Modifications() )
   if( touches_excluded_objective( submod.get() ) )
    return( true );
  return( false );
  }

 if( auto om = memo_cast< const ObjectiveMod * >( mod ) )
  return( is_objective_excluded( om->get_Block() ) );

 const Function * f = nullptr;
 if( auto fm = memo_cast< const FunctionMod * >( mod ) )
  f = fm->function();
 else
  if( auto fvm = memo_cast< const FunctionModVars * >( mod ) )
   f = fvm->function();
 if( ! f )
  return( false );

 auto obj = memo_cast< const Objective * >( f->get_Observer() );
 return( obj && is_objective_excluded( obj->get_Block() ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::var_modification( const VariableMod * mod )
{
 auto var = static_cast< const ColVariable * >( mod->variable() );

 // update the number of integer variables, which a relaxation does not
 // count [see load_problem()]
 if( ( ! relax_int_vars ) &&
     ( ColVariable::is_integer( mod->old_state() ) !=
       ColVariable::is_integer( mod->new_state() ) ) ) {
  if( ColVariable::is_integer( mod->new_state() ) )
   ++int_vars;
  else
   --int_vars;
  }

 if( lb.empty() && xctype.empty() )
  return;

 int idx = index_of_variable( var );

 // update bounds (if any)
 if( ! lb.empty() ) {
  auto bd = MILPSolver::get_problem_bounds( *var );
  lb[ idx ] = bd[ 0 ];
  ub[ idx ] = bd[ 1 ];
  }

 // update variable type (if any)
 if( ! xctype.empty() ) {
  if( var->is_integer() && ( ! relax_int_vars ) ) {
   if( var->is_unitary() && var->is_positive() )
    xctype[ idx ] = 'B';
   else
    xctype[ idx ] = 'I';
   }
  else
   xctype[ idx ] = 'C';
  }
 } // end( MILPSolver::var_modification )

/*--------------------------------------------------------------------------*/

void MILPSolver::objective_modification( const ObjectiveMod * mod )
{
 switch( mod->type() ) {
  case( ObjectiveMod::eSetMin ): objsense = 1; break;
  case( ObjectiveMod::eSetMax ): objsense = -1; break;
  default:
   throw( std::invalid_argument(
              "MILPSolver::objective_modification: "
              "invalid type of ObjectiveMod" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::const_modification( const ConstraintMod * mod )
{
 // this Modification has nothing to do if these are empty
 if( rhs.empty() )
  return;

 auto * con = memo_cast< FRowConstraint * >( mod->constraint() );
 if( ! con )  // non-FRowConstraint Mods are silently ignored
  return;

 switch( mod->type() ) {
  case( ConstraintMod::eRelaxConst ):
  case( ConstraintMod::eEnforceConst ):
  case( RowConstraintMod::eChgLHS ):
  case( RowConstraintMod::eChgRHS ):
  case( RowConstraintMod::eChgBTS ):
   read_row_sides( *con , index_of_constraint( con ) );
   break;
  default:
   throw( std::invalid_argument(
              "MILPSolver::const_modification: "
              "invalid type of ConstraintMod" ) );
  }
 }  // end( MILPSolver::const_modification )

/*--------------------------------------------------------------------------*/

void MILPSolver::relaxed_bound_modification( OneVarConstraint * con )
{
 // both bounds of the column are read again, the relaxed OneVarConstraint
 // being out of them [see block_bounds()]: the change of both sides of
 // the OneVarConstraint, which every back-end makes in its own way
 const OneVarConstraintMod mod( con , RowConstraintMod::eChgBTS , false );
 bound_modification( & mod );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::bound_modification( const OneVarConstraintMod * mod )
{
 // this modification has nothing to do if these are empty
 if( lb.empty() )
  return;

 auto con = static_cast< OneVarConstraint * >( mod->constraint() );
 auto var = static_cast< ColVariable * >( con->get_active_var( 0 ) );
 int idx = index_of_variable( var );

 switch( mod->type() ) {
  case( RowConstraintMod::eChgLHS ):
   lb[ idx ] = get_problem_lb( *var );
   break;
  case( RowConstraintMod::eChgRHS ):
   ub[ idx ] = get_problem_ub( *var );
   break;
  case( RowConstraintMod::eChgBTS ): {
   auto bd = MILPSolver::get_problem_bounds( *var );
   lb[ idx ] = bd[ 0 ];
   ub[ idx ] = bd[ 1 ];
   break;
   }
  default:
   throw( std::invalid_argument(
              "MILPSolver::bound_modification: "
              "invalid type of OneVarConstraintMod" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::objective_function_modification( const FunctionMod * mod )
{
 // this modification has nothing to do if these are empty
 if( objective.empty() )
  return;

 auto * f = mod->function();
 const double w = objective_weight( f );

 // important note: a ColVariable may appear in multiple FRealObjective, this
 // meaning that all the corresponding terms will be present in the final
 // objective summed together (the Objective of a Block is the sum of its own
 // Objective plus the Objective of all its sub-Block, recursively); this has
 // to be properly taken into account

 // C05FunctionModLin - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // we exploit the delta() vector of C05FunctionModLin, giving the difference
 // between the new and the old value of the linear coefficient, to update
 // the objective[] values without having to recompute them: since they are
 // (potentially) a sum of terms, recomputing them would require fetching
 // back all the terms, while the delta() can just be applied to the sum; a
 // DQuadFunction (a QuadFunction too) keeps its linear coefficients in
 // objective[] as a LinearFunction does, its quadratic ones being apart

 if( auto * modl = memo_cast< const C05FunctionModLin * >( mod ) ) {
  if( ( ! memo_cast< const LinearFunction * >( f ) ) &&
      ( ! memo_cast< const DQuadFunction * >( f ) ) )
   throw( std::invalid_argument(  // this should never happen
              "MILPSolver::objective_function_modification: "
              "unknown type of Objective Function" ) );

  for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
   auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
   const int j = index_of_variable( var );
   if( j == Inf< int >() ) {  // not a column: the problem is loaded again
    f_reset = true;           // [see outside_terms_change()]
    return;
    }
   objective[ j ] += w * modl->delta()[ i ];
   }
  return;
  }

 // a change of the constant only, by its shift
 if( ( typeid( *mod ) == typeid( C05FunctionMod ) ) &&
     ( static_cast< const C05FunctionMod * >( mod )->type() ==
       C05FunctionMod::NothingChanged ) && std::isfinite( mod->shift() ) ) {
  constant_value += w * mod->shift();
  return;
  }

 // any other change gives no difference to add, and the coefficients of f
 // cannot be written in place of those of the columns, each of which sums
 // those of all the Objective it is in: the problem is loaded again
 if( memo_cast< const LinearFunction * >( f ) ||
     memo_cast< const DQuadFunction * >( f ) ) {
  f_reset = true;
  return;
  }

 // this should never happen
 throw( std::invalid_argument(
            "MILPSolver::objective_function_modification: "
            "unsupported type of Objective Function" ) );

 }  // end( MILPSolver::objective_function_modification )

/*--------------------------------------------------------------------------*/

void MILPSolver::constraint_function_modification( const FunctionMod * mod )
{
 // with the matrix kept up to date, a change of the coefficients of a
 // linear row has the row read again at the end of the queue [see
 // apply_pending_structure()], since a coefficient may be the sum of many
 // terms of the same Variable; anything else has the problem loaded again
 if( structure_tracked() ) {
  auto lf = memo_cast< const LinearFunction * >( mod->function() );
  if( ! lf )
   return;
  auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
  if( ! con )
   return;
  const int row = index_of_constraint( con );
  if( row == Inf< int >() )  // not a row of the problem, e.g., of the pool
   return;
  if( memo_cast< const C05FunctionModLin * >( mod ) )
   dirty_row( row );
  else
   f_reset = true;
  return;
  }

 // this modification has nothing to do if these are empty
 if( matval.empty() )
  return;

 auto * f = mod->function();

 auto * lf = memo_cast< const LinearFunction * >( f );
 if( ! lf )
  return;

 auto * con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )  // non-FRowConstraint Mods are silently ignored
  return;

 auto row = index_of_constraint( con );
 // Note: the per-backend overrides update the constraint matrix in place;
 // the base method only validates the lookup. The draft below illustrates
 // the shape of the implementation each backend specialises.
 // C05FunctionModLin
 // --------------------------------------------------------------------------
 // if( const auto * modl = dynamic_cast< C05FunctionModLin * >( mod ) ) {
 //
 //  for( int i = 0; i < modl->vars().size(); ++i ) {
 //   auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
 //   auto col = index_of_variable( var );
 //
 //   auto it = lower_bound( matind.begin() + matbeg[ col ],
 //                          matind.begin() + matbeg[ col + 1 ],
 //                          row );
 //   if( *it == row ) {
 //    matval[ std::distance( matind.begin(), it ) ] += modl->delta()[ i ];
 //   }
 //  }
 // }

 // Fallback method - Reload all coefficients
 // --------------------------------------------------------------------------
 // for( auto var : lf->get_v_var() ) {
 //  auto col = index_of_variable( var.first );
 //
 //  auto it = lower_bound( matind.begin() + matbeg[ col ],
 //                         matind.begin() + matbeg[ col + 1 ],
 //                         row );
 //  if( *it == row ) {
 //   matval[ std::distance( matind.begin(), it ) ] = var.second;
 //  }
 // }
 throw( std::logic_error(
            "MILPSolver::constraint_function_modification: "
            "not implemented yet" ) );

 }  // end( MILPSolver::constraint_function_modification )

/*--------------------------------------------------------------------------*/

void MILPSolver::objective_fvars_modification( const FunctionModVars * mod )
{
 // this modification has nothing to do if these are empty
 if( objective.empty() )
  return;

 auto * f = mod->function();
 const double w = objective_weight( f );

 // Check the modification type
 if( ( ! memo_cast< const C05FunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "MILPSolver::objective_fvars_modification: "
             "this type of FunctionModVars is not handled" ) );

 if( auto * lf = memo_cast< const LinearFunction * >( f ) ) {
  // Linear objective function

  // a removed Variable is no longer in f, whose coefficient has then to
  // be taken out of the sum in its column with no means to know it: the
  // problem is loaded again, as it is for an added one that is not a column
  if( ! mod->added() ) {
   f_reset = true;
   return;
   }

  // the coefficients the Modification gives the Variable, to which the
  // differences of the changes that follow it in the queue are added [see
  // objective_function_modification()], rather than those that the
  // Function has now, which already have them
  if( auto modl = memo_cast< const LinearFunctionModVarsAddd * >( mod ) ;
      modl && ( modl->coeff().size() == mod->vars().size() ) ) {
   for( Index i = 0 ; i < mod->vars().size() ; ++i ) {
    const int j = index_of_variable(
		   static_cast< const ColVariable * >( mod->vars()[ i ] ) );
    if( j == Inf< int >() ) {
     f_reset = true;
     return;
     }
    objective[ j ] += w * modl->coeff()[ i ];
    }
   f_changed |= kObj;
   return;
   }

  for( auto * it1 : mod->vars() )
   for( auto it2: lf->get_v_var() )
    if( it1 == it2.first ) {
     const int j = index_of_variable( it2.first );
     if( j == Inf< int >() ) {
      f_reset = true;
      return;
      }
     objective[ j ] += w * it2.second;
     break;
     }

  f_changed |= kObj;
  return;
  }

 if( auto * qf = memo_cast< const DQuadFunction * >( f ) ) {
  // Quadratic objective function

  // as in the linear case
  if( ! mod->added() ) {
   f_reset = true;
   return;
   }

  f_changed |= kObj | kQuad;
  if( auto modq = memo_cast< const DQuadFunctionModVarsAddd * >( mod ) ;
      modq && ( modq->coeff().size() == mod->vars().size() ) ) {
   for( Index i = 0 ; i < mod->vars().size() ; ++i ) {
    const int j = index_of_variable(
		   static_cast< const ColVariable * >( mod->vars()[ i ] ) );
    if( j == Inf< int >() ) {
     f_reset = true;
     return;
     }
    objective[ j ] += w * modq->coeff()[ i ].first;
    q_objective[ j ] += w * modq->coeff()[ i ].second;
    }
   return;
   }

  for( auto * it1 : mod->vars() )
   for( auto it2: qf->get_v_var() )
    if( it1 == std::get< 0 >( it2 ) ) {
     const int idx = index_of_variable( std::get< 0 >( it2 ) );
     if( idx == Inf< int >() ) {
      f_reset = true;
      return;
      }
     objective[ idx ] += w * std::get< 1 >( it2 );
     q_objective[ idx ] += w * std::get< 2 >( it2 );
     break;
     }

  return;
  }

 // This should never happen
 throw( std::invalid_argument(
            "MILPSolver::objective_fvars_modification: "
            "unsupported type of Objective Function" ) );

 }  // end( MILPSolver::objective_fvars_modification )

/*--------------------------------------------------------------------------*/

void MILPSolver::constraint_fvars_modification( const FunctionModVars * mod )
{
 // with the matrix kept up to date, Variable added to a linear row of the
 // matrix: the entries of the columns added in this queue wait for its end
 // [see apply_pending_structure()], with the coefficient that the row has
 // now; a column that was there has the row read again; a row added in
 // this queue is read whole anyway; a removal has the problem loaded again
 if( structure_tracked() ) {
  auto lf = memo_cast< const LinearFunction * >( mod->function() );
  if( ! lf )
   return;
  auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
  if( ! con )
   return;
  const int row = index_of_constraint( con );
  if( row == Inf< int >() )  // not a row of the problem, e.g., of the pool
   return;
  if( row >= f_alive_rows )  // a row added in this queue
   return;
  if( ! mod->added() ) {
   f_reset = true;
   return;
   }
  const auto & vp = lf->get_v_var();
  for( auto v : mod->vars() ) {
   auto var = static_cast< const ColVariable * >( v );
   const int j = index_of_variable( var );
   if( j == Inf< int >() ) {  // not a column [see outside_terms_change()]
    f_reset = true;
    return;
    }
   if( j < f_alive_cols ) {
    dirty_row( row );
    continue;
    }
   const auto k = added_position( *lf , var );
   if( k >= vp.size() ) {  // no longer in the row: read it again
    dirty_row( row );
    continue;
    }
   f_pend_ents.push_back(
    { row , j , vp[ k ].second * constraints_weight( var , con ) } );
   }
  f_changed |= kRows;
  return;
  }

 // this modification has nothing to do if these are empty
 if( matval.empty() )
  return;

 auto * lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 // Check the modification type
 if( ( ! memo_cast< const C05FunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "MILPSolver::constraint_fvars_modification: "
             "this type of FunctionModVars is not handled" ) );

 // Get indices and coefficients
 auto * con = memo_cast< FRowConstraint * >( lf->get_Observer() );
 if( ! con )  // non-FRowConstraint Mods are silently ignored
  return;

 auto row = index_of_constraint( con );
 // Add/Remove of single coefficients within an existing row is not
 // wired in the base class; the per-backend overrides are expected to
 // handle it. Reaching here means a backend forgot to override.
 throw( std::logic_error(
            "MILPSolver::constraint_fvars_modification: "
            "not implemented in the base class" ) );

 }  // end( MILPSolver::constraint_fvars_modification )

/*--------------------------------------------------------------------------*/

void MILPSolver::dynamic_modification( const BlockModAD * mod )
{
 if( auto tmod = memo_cast< const BlockModAdd< FRowConstraint > * >( mod
									) ) {
  // a back-end that takes quadratic rows [see takes_quad_rows()] adds them
  // in place, one that does not refuses them as its load_problem() does;
  // a row of any other Function makes the problem be loaded again, and so
  // does any row that is not linear for a back-end that reloads in place
  // [see updates_structure_in_place()]
  int nquad = 0;
  for( auto * i : tmod->added() ) {
   auto f = i->get_function();
   if( memo_cast< const LinearFunction * >( f ) )
    continue;
   if( f_in_place_structure ) {
    f_reset = true;
    return;
    }
   if( is_quad_function( f ) ) {
    if( ! takes_quad_rows() )
     refuse( quad_rows_refusal() );
    ++nquad;
    continue;
    }
   f_reset = true;
   return;
   }
  numquadrows += nquad;

  if( ! m_cut_pool.empty() ) {
   // the rows of the pool are not rows of the model
   std::vector< const FRowConstraint * > rows;
   rows.reserve( tmod->added().size() );
   for( auto * i : tmod->added() )
    if( ! m_cut_pool.count( i ) )
     rows.push_back( i );
   if( rows.size() == 1 )
    add_dynamic_constraint( rows.front() );
   else
    if( ! rows.empty() )
     add_dynamic_constraints( rows );
   return;
   }

  const auto & added = tmod->added();
  if( added.size() <= 1 ) {
   // single-row fast path: no need to materialise a vector copy when
   // there is at most one constraint to insert, and the derived
   // :MILPSolver's add_dynamic_constraints() default would just loop
   // over a length-1 vector to the same effect
   for( auto * i : added )
    add_dynamic_constraint( i );
   }
  else {
   // batch path: hand the whole list to add_dynamic_constraints() so
   // back-ends that expose a multi-row insertion API (CPLEX
   // CPXaddrows / Gurobi GRBaddconstrs / HiGHS Highs_addRows) can push
   // every row in a single call instead of paying the per-row overhead
   // of repeatedly touching their internal model. The typical trigger
   // is a PolyhedralFunctionModAddd retraduced by the owning
   // PolyhedralFunctionBlock into a single batched
   // add_dynamic_constraints(f_const, newc, ...)
   std::vector< const FRowConstraint * > batch;
   batch.reserve( added.size() );
   for( auto * i : added )
    batch.push_back( i );
   add_dynamic_constraints( batch );
   }

  return;
  }

 if( auto tmod = memo_cast< const BlockModRmv< FRowConstraint > * >( mod
									) ) {
  std::vector< const FRowConstraint * > rows;
  rows.reserve( tmod->removed().size() );
  int nquad = 0;
  for( const auto & i : tmod->removed() ) {
   if( is_quad_function( i.get_function() ) )  // counted as by
    ++nquad;                                    // load_problem()
   if( ! erase_from_cut_pool( & i ) )  // a row of the pool is not in the
    rows.push_back( & i );             // model
   }

  remove_dynamic_constraints( rows );
  numquadrows -= nquad;
  return;
  }

 if( auto tmod = memo_cast< const BlockModAdd< ColVariable > * >( mod
								     ) ) {
  add_dynamic_variables( std::vector< const ColVariable * >(
                          tmod->added().begin() , tmod->added().end() ) );

  return;
  }

 if( auto tmod = memo_cast< const BlockModRmv< ColVariable > * >( mod
								    ) ) {
  std::vector< const ColVariable * > cols;
  cols.reserve( tmod->removed().size() );
  for( const auto & i : tmod->removed() )
   cols.push_back( & i );

  remove_dynamic_variables( cols );
  return;
  }

 // ConeConstraint added or removed: the added ones are refused here [see
 // refuse()] if the back-end does not take them, and loaded at the end of
 // the queue; the removed ones leave the back-end and their slot now, so
 // that an added one can take it, and are kept in f_crmv until the end of
 // the queue
 if( is_cone_mod( mod ) ) {
  if( f_in_place_structure ) {  // loaded again whole, as before
   f_reset = true;
   return;
   }
  std::vector< Constraint * > els;
  mod->get_elements( els );
  if( mod->is_added() ) {
   try {
    for( auto c : els )
     check_cone( *static_cast< ConeConstraint * >( c ) ,
		 "MILPSolver::dynamic_modification" );
    }
   catch( const std::invalid_argument & e ) {
    refuse( e.what() );  // as at the load
    }
   for( auto c : els )
    f_cadd.push_back( static_cast< ConeConstraint * >( c ) );
   return;
   }
  for( auto c : els ) {
   auto cone = static_cast< ConeConstraint * >( c );
   f_crmv.insert( cone );
   if( auto it = m_cone_slot.find( cone ) ; it != m_cone_slot.end() ) {
    const int slot = it->second;
    release_cone( slot );
    m_cone_slot.erase( it );
    v_cone[ slot ] = nullptr;
    v_cone_free.push_back( slot );
    }
   }
  f_cone_rmv = true;
  return;
  }

 // all that has remained to do is to deal with OneVarConstraint
 // we deal with this using the base class BlockModAD, which is *not*
 // template, to be able to deal with all derived classes from
 // OneVarConstraint at once
 if( auto tmod = memo_cast< const BlockModAD * >( mod ) ) {
  // the bounds added or removed are loaded again whole, as before, by a
  // back-end that reloads in place
  if( f_in_place_structure ) {
   f_reset = true;
   return;
   }
  if( mod->is_variable() )
   throw( std::invalid_argument(
              "MILPSolver::dynamic_modification: "
              "adding non-ColVariable not supported" ) );

  std::vector< Constraint * > mdcns;
  mod->get_elements( mdcns );
  if( mdcns.empty() )  // this should not happen, but ...
   return;             // there you go

  if( ! memo_cast< OneVarConstraint * >( mdcns.front() ) )
   throw( std::invalid_argument(
              "MILPSolver::dynamic_modification: "
              "adding unsupported Constraint type" ) );
  // the slots of the bounds of the columns are kept here, whatever the
  // back-end keeps of the problem [see add_column_bound()]
  if( mod->is_added() )
   for( auto cnst : mdcns ) {
    auto con = static_cast< OneVarConstraint * >( cnst );
    add_column_bound( con );
    add_dynamic_bound( con );
    }
  else
   for( auto cnst : mdcns ) {
    auto con = static_cast< OneVarConstraint * >( cnst );
    remove_column_bound( con );
    remove_dynamic_bound( con );
    }

  return;
  }

 throw( std::invalid_argument(
            "MILPSolver::dynamic_modification: "
            "unknown type of BlockModAD" ) );

 }  // end( MILPSolver::dynamic_modification )

/*--------------------------------------------------------------------------*/

bool MILPSolver::is_cone_mod( const BlockModAD * mod )
{
 if( mod->is_variable() )
  return( false );
 std::vector< Constraint * > els;
 mod->get_elements( els );
 return( ( ! els.empty() ) &&
	 memo_cast< const ConeConstraint * >( els.front() ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::check_cone( const ConeConstraint & c ,
			     const char * where ) const
{
 const auto k = c.get_dimension();
 if( ! c.valid_dimension( k ) )
  throw( std::invalid_argument( std::string( where ) +
   ": a ConeConstraint has dimension " + std::to_string( k ) +
   ", not valid for the " + c.cone_name() ) );

 if( ! supports_cone( c ) )
  throw( std::invalid_argument( std::string( where ) + ": " + classname() +
   " does not support the " + c.cone_name() + " of dimension " +
   std::to_string( k ) ) );

 for( auto v : c.get_variables() )
  if( ! is_mine( v->get_Block() ) )
   throw( std::invalid_argument( std::string( where ) + ": a "
    "ConeConstraint in a Variable that is not a column of the problem is "
    "not supported" ) );

 if( f_cons_weighted )
  for( auto v : c.get_variables() )
   if( constraints_weight( v , & c ) != 1 )
    throw( std::invalid_argument( std::string( where ) + ": a "
     "constraints weight [see Block::set_constraints_weight()] in a "
     "ConeConstraint, which is not separable by Block, is not supported" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::cone_modification( const ConeConstraint * cone )
{
 f_cchg.insert( const_cast< ConeConstraint * >( cone ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::flush_cones( void )
{
 // the ConeConstraint added and not removed take a slot, a free one first
 std::vector< int > added;
 for( auto c : f_cadd ) {
  if( f_crmv.count( c ) || m_cone_slot.count( c ) )
   continue;
  int slot;
  if( v_cone_free.empty() ) {
   slot = int( v_cone.size() );
   v_cone.push_back( c );
   }
  else {
   slot = v_cone_free.back();
   v_cone_free.pop_back();
   v_cone[ slot ] = c;
   }
  m_cone_slot.emplace( c , slot );
  added.push_back( slot );
  }
 std::sort( added.begin() , added.end() );

 // the changed ones that have a slot and were not just added; one without a
 // slot was changed before its addition, or was not of the problem
 std::vector< int > changed;
 for( auto c : f_cchg ) {
  if( f_crmv.count( c ) )
   continue;
  const int slot = cone_slot( c );
  if( ( slot >= 0 ) &&
      ( ! std::binary_search( added.begin() , added.end() , slot ) ) )
   changed.push_back( slot );
  }
 std::sort( changed.begin() , changed.end() );

 if( ! added.empty() )
  add_cones( added );
 if( ! changed.empty() )
  change_cones( changed );

 clear_cone_queue();
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::clear_cone_queue( void )
{
 f_cadd.clear();
 f_cchg.clear();
 f_crmv.clear();
 f_cheld.clear();  // the removed ConeConstraint may now be deleted
 f_cone_rmv = false;
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::add_cones( const std::vector< int > & slots )
{
 throw( std::logic_error( "MILPSolver::add_cones: " + classname() +
			  " does not take ConeConstraint" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::change_cones( const std::vector< int > & slots )
{
 throw( std::logic_error( "MILPSolver::change_cones: " + classname() +
			  " does not take ConeConstraint" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::release_cone( int slot )
{
 throw( std::logic_error( "MILPSolver::release_cone: " + classname() +
			  " does not take ConeConstraint" ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::cone_map( int slot , std::vector< int > & beg ,
			   std::vector< int > & ind ,
			   std::vector< double > & val ,
			   std::vector< double > & g ) const
{
 const auto c = v_cone[ slot ];
 const Index k = c->get_dimension();
 const auto & vars = c->get_variables();
 const auto & terms = c->get_terms();

 std::vector< int > col( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i ) {
  col[ i ] = index_of_variable( vars[ i ] );
  if( ( col[ i ] < 0 ) || ( col[ i ] >= numcols ) )
   throw( std::logic_error( "MILPSolver::cone_map: a Variable of a "
			    "ConeConstraint has no column" ) );
  }

 // the terms by row, in the order they come within each row
 beg.assign( k + 1 , 0 );
 for( const auto & t : terms )
  ++beg[ t.row + 1 ];
 for( Index i = 0 ; i < k ; ++i )
  beg[ i + 1 ] += beg[ i ];
 ind.resize( terms.size() );
 val.resize( terms.size() );
 std::vector< int > pos( beg.begin() , beg.end() - 1 );
 for( const auto & t : terms ) {
  const int p = pos[ t.row ]++;
  ind[ p ] = col[ t.var ];
  val[ p ] = t.coeff;
  }

 g.assign( c->get_constant_term().begin() , c->get_constant_term().end() );
 g.resize( k , 0 );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::add_dynamic_constraint( const FRowConstraint * con )
{
 register_dynamic_constraints(
                     std::span< const FRowConstraint * const >( & con , 1 ) );

 // The CSC matrix (matbeg/matcnt/matind/matval) is the snapshot produced
 // by load_problem(); we do NOT mutate it here. Inserting a row into a
 // column-major CSC means scanning the LinearFunction of `con` and pushing
 // an entry into every involved column's slice, which is O(nnz_total) and
 // not worth the bookkeeping: the snapshot is only used to push the model
 // to the back-end at load_problem() time. After this point each derived
 // :MILPSolver holds its own internal model and applies the row directly
 // via its native API in its own override of add_dynamic_constraint().
 // Therefore leaving the CSC stale is safe as long as load_problem() is not
 // invoked again on this Solver instance

 }  // end( MILPSolver::add_dynamic_constraint )

/*--------------------------------------------------------------------------*/

void MILPSolver::register_dynamic_constraints(
                              std::span< const FRowConstraint * const > cons )
{
 if( cons.empty() )
  return;

 // the new pairs are appended, sorted among themselves and merged with the
 // old ones, which are sorted by address
 const auto old = dcon_to_idx.size();
 dcon_to_idx.reserve( old + cons.size() );
 idx_to_dcon.reserve( idx_to_dcon.size() + cons.size() );
 for( auto * con : cons ) {
  dcon_to_idx.emplace_back( con , numrows++ );
  idx_to_dcon.emplace_back( con );
  track_inverted_row( con );

  // the matrix kept up to date reads the row at the end of the queue [see
  // apply_pending_structure()], the names follow the rows (the new one has
  // none, the back-ends that read them not keeping the arrays), and the
  // row is new to the problem the back-end has last read
  if( structure_tracked() ) {
   rowname.push_back( nullptr );
   f_changed |= kRows | kSides;
   }
  if( f_prev_current )
   v_prev_row.push_back( -1 );

  // update the vectors (if any)
  if( rhs.empty() )
   continue;

  auto con_lhs = con->get_lhs();
  auto con_rhs = con->get_rhs();
  if( con_lhs >= con_rhs ) {  // also LHS > RHS [see track_inverted_row()]
   sense.emplace_back( 'E' );
   rhs.emplace_back( con_rhs );
   rngval.emplace_back( 0 );
   }
  else
   if( con_lhs == -Inf< double >() ) {
    sense.emplace_back( 'L' );
    rhs.emplace_back( con_rhs );
    rngval.emplace_back( 0 );
    }
   else
    if( con_rhs == Inf< double >() ) {
     sense.emplace_back( 'G' );
     rhs.emplace_back( con_lhs );
     rngval.emplace_back( 0 );
     }
    else {
     sense.emplace_back( 'R' );
     rhs.emplace_back( con_lhs );
     rngval.emplace_back( con_rhs - con_lhs );
     }

  // with the matrix kept up to date, the sides as the load reads them (a
  // relaxed row is free)
  if( structure_tracked() )
   read_row_sides( *con , numrows - 1 );
  }

 auto by_address = []( const con_int & a , const con_int & b ) {
  return( a.first < b.first );
  };
 auto mid = dcon_to_idx.begin() + old;
 if( cons.size() > 1 )
  std::sort( mid , dcon_to_idx.end() , by_address );
 if( old && ( mid->first < ( mid - 1 )->first ) )
  std::inplace_merge( dcon_to_idx.begin() , mid , dcon_to_idx.end() ,
                      by_address );

 }  // end( MILPSolver::register_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void MILPSolver::add_dynamic_variable( const ColVariable * var )
{
 register_dynamic_variables(
                        std::span< const ColVariable * const >( & var , 1 ) );

 // The CSC matrix (matbeg/matcnt/matind/matval) is left untouched: see the
 // comment in add_dynamic_constraint() for the rationale. The derived
 // :MILPSolver plumbs the new column into its own back-end model via its
 // override. Leaving the CSC stale here is safe as long as load_problem()
 // is not invoked again on this Solver instance

 }  // end( MILPSolver::add_dynamic_variable )

/*--------------------------------------------------------------------------*/

void MILPSolver::register_dynamic_variables(
                                 std::span< const ColVariable * const > vars )
{
 if( vars.empty() )
  return;

 // as in register_dynamic_constraints()
 const auto old = dvar_to_idx.size();
 dvar_to_idx.reserve( old + vars.size() );
 idx_to_dvar.reserve( idx_to_dvar.size() + vars.size() );
 for( auto * var : vars ) {
  dvar_to_idx.emplace_back( var , numcols++ );
  idx_to_dvar.emplace_back( var );

  // as in register_dynamic_constraints(): the column is empty until its
  // entries come
  if( structure_tracked() ) {
   colname.push_back( nullptr );
   f_changed |= kCols | kBounds | kObj;
   }
  if( f_prev_current )
   v_prev_col.push_back( -1 );

  // update the counters
  if( var->is_integer() && ( ! relax_int_vars ) )
   ++int_vars;

  // update the LB/UB vectors (if any): a Variable may come already fixed
  if( ! lb.empty() ) {
   auto bd = MILPSolver::get_problem_bounds( *var );
   fix_bounds( *var , bd );
   lb.emplace_back( bd[ 0 ] );
   ub.emplace_back( bd[ 1 ] );
   }

  // update the objective vectors
  if( ! objective.empty() ) {
   objective.push_back( 0 );
   if( ! q_objective.empty() )
    q_objective.push_back( 0 );
   }

  // update the variable type vector
  if( ! xctype.empty() ) {
   if( var->is_integer() && ( ! relax_int_vars ) ) {
    if( var->is_unitary() && var->is_positive() )
     xctype.emplace_back( 'B' );
    else
     xctype.emplace_back( 'I' );
    }
   else
    xctype.emplace_back( 'C' );
   }

  // the OneVarConstraint associated with the variable
  scan_dynamic_variable_bound( *var );
  }

 auto by_address = []( const var_int & a , const var_int & b ) {
  return( a.first < b.first );
  };
 auto mid = dvar_to_idx.begin() + old;
 if( vars.size() > 1 )
  std::sort( mid , dvar_to_idx.end() , by_address );
 if( old && ( mid->first < ( mid - 1 )->first ) )
  std::inplace_merge( dvar_to_idx.begin() , mid , dvar_to_idx.end() ,
                      by_address );

 }  // end( MILPSolver::register_dynamic_variables )

/*--------------------------------------------------------------------------*/

void MILPSolver::add_dynamic_bound( const OneVarConstraint * con )
{
 // this modification has nothing to do if these are empty
 if( lb.empty() )
  return;

 auto var = static_cast< ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )
  throw( std::logic_error(
             "MILPSolver::add_dynamic_bound: "
             "added a bound on no Variable" ) );

 int idx = index_of_variable( var );
 if( idx == Inf< int >() )
  throw( std::logic_error(
             "MILPSolver::add_dynamic_bound: "
             "added a bound on unknown Variable" ) );

 auto bd = MILPSolver::get_problem_bounds( *var );
 lb[ idx ] = bd[ 0 ];
 ub[ idx ] = bd[ 1 ];
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::remove_dynamic_constraint( const FRowConstraint * con )
{
 forget_dynamic_constraints(
                     std::span< const FRowConstraint * const >( & con , 1 ) );

 }  // end( MILPSolver::remove_dynamic_constraint )

/*--------------------------------------------------------------------------*/

namespace {

/// erases from v the positions del[ i ] - off, del being sorted, in one pass
template< class V >
void erase_sorted( V & v , const std::vector< int > & del , int off )
{
 std::size_t w = 0 , d = 0;
 for( std::size_t r = 0 ; r < v.size() ; ++r ) {
  if( ( d < del.size() ) && ( int( r ) + off == del[ d ] ) ) {
   ++d;
   continue;
   }
  if( w != r )
   v[ w ] = std::move( v[ r ] );
  ++w;
  }
 v.resize( w );
 }

/// the number of elements of the sorted del that are smaller than i
int below( const std::vector< int > & del , int i )
{
 return( int( std::lower_bound( del.begin() , del.end() , i ) -
              del.begin() ) );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/

void MILPSolver::forget_dynamic_constraints(
                              std::span< const FRowConstraint * const > cons )
{
 if( cons.empty() )
  return;

 // the indices of the rows, before the removal
 std::vector< int > del;
 del.reserve( cons.size() );
 for( auto * con : cons ) {
  auto it = std::lower_bound( dcon_to_idx.begin() , dcon_to_idx.end() , con ,
                              []( const con_int & p ,
                                  const FRowConstraint * c ) {
                               return( p.first < c );
                               } );
  if( ( it == dcon_to_idx.end() ) || ( it->first != con ) )
   throw( std::runtime_error(
              "MILPSolver::remove_dynamic_constraint: "
              "dynamic constraint not found" ) );
  del.push_back( it->second );
  }
 std::sort( del.begin() , del.end() );
 del.erase( std::unique( del.begin() , del.end() ) , del.end() );

 if( ! f_inverted_rows.empty() )
  for( auto * con : cons )
   f_inverted_rows.erase( con );

 erase_rows( del );

 }  // end( MILPSolver::forget_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void MILPSolver::erase_rows( const std::vector< int > & del )
{
 if( del.empty() )
  return;

 // the matrix, if kept, is updated only if it is kept up to date [see
 // structure_tracked()]
 const bool track = structure_tracked();
 if( ( ! matval.empty() ) && ( ! track ) )
  throw( std::logic_error(
             "MILPSolver::erase_rows: removing rows with the matrix kept "
             "is not implemented" ) );

 // the indices, sorted and distinct, are checked before anything changes
 for( std::size_t k = 0 ; k < del.size() ; ++k )
  if( ( del[ k ] < static_cons ) ||
      ( del[ k ] >= static_cons + int( idx_to_dcon.size() ) ) ||
      ( k && ( del[ k ] <= del[ k - 1 ] ) ) )
   throw( std::logic_error( "MILPSolver::erase_rows: a row that is not "
                            "after the static ones, or not sorted" ) );

 // the dictionaries: the removed go, the others move down by as many
 // removed rows as come before them
 std::erase_if( dcon_to_idx , [ & del ]( const con_int & p ) {
  return( std::binary_search( del.begin() , del.end() , p.second ) );
  } );
 for( auto & p : dcon_to_idx )
  p.second -= below( del , p.second );
 erase_sorted( idx_to_dcon , del , static_cons );

 // update the counter
 numrows -= int( del.size() );

 // update the vectors, if any
 if( ! rhs.empty() ) {
  erase_sorted( sense , del , 0 );
  erase_sorted( rhs , del , 0 );
  erase_sorted( rngval , del , 0 );
  }

 // the rows of the problem the back-end has last read
 if( f_prev_current )
  erase_sorted( v_prev_row , del , 0 );

 if( ! track )
  return;

 // the names, those of the removed rows given back
 for( auto i : del )
  if( std::size_t( i ) < rowname.size() )
   delete[] rowname[ i ];
 erase_sorted( rowname , del , 0 );

 // the rows of the matrix: the removed ones out, the others down, their
 // entries changed once at the end of the queue [see
 // apply_pending_structure()]; the rows to be read again and the entries
 // waiting for it follow them
 if( f_csc_rowmap.empty() ) {
  f_csc_rowmap.resize( f_csc_rows );
  std::iota( f_csc_rowmap.begin() , f_csc_rowmap.end() , 0 );
  }
 for( auto & r : f_csc_rowmap )
  if( r >= 0 )
   r = std::binary_search( del.begin() , del.end() , r ) ? -1
       : r - below( del , r );
 f_alive_rows -= below( del , f_alive_rows );

 std::erase_if( f_dirty_rows , [ & del ]( int r ) {
  return( std::binary_search( del.begin() , del.end() , r ) ); } );
 for( auto & r : f_dirty_rows )
  r -= below( del , r );

 std::erase_if( f_pend_ents , [ & del ]( const PendingEntry & e ) {
  return( std::binary_search( del.begin() , del.end() , e.row ) ); } );
 for( auto & e : f_pend_ents )
  e.row -= below( del , e.row );

 f_changed |= kRows;

 }  // end( MILPSolver::erase_rows )

/*--------------------------------------------------------------------------*/

void MILPSolver::remove_dynamic_variable( const ColVariable * var )
{
 forget_dynamic_variables(
                        std::span< const ColVariable * const >( & var , 1 ) );

 }  // end( MILPSolver::remove_dynamic_variable )

/*--------------------------------------------------------------------------*/

void MILPSolver::forget_dynamic_variables(
                                 std::span< const ColVariable * const > vars )
{
 if( vars.empty() )
  return;

 // the indices of the columns, before the removal
 std::vector< int > del;
 del.reserve( vars.size() );
 for( auto * var : vars ) {
  auto it = std::lower_bound( dvar_to_idx.begin() , dvar_to_idx.end() , var ,
                              []( const var_int & p , const ColVariable * v ) {
                               return( p.first < v );
                               } );
  if( ( it == dvar_to_idx.end() ) || ( it->first != var ) )
   throw( std::runtime_error(
              "MILPSolver::remove_dynamic_variable: "
              "dynamic variable not found" ) );
  del.push_back( it->second );
  m_more_bounds.erase( var );
  if( var->is_integer() && ( ! relax_int_vars ) )
   --int_vars;
  }
 std::sort( del.begin() , del.end() );
 del.erase( std::unique( del.begin() , del.end() ) , del.end() );

 erase_cols( del );

 }  // end( MILPSolver::forget_dynamic_variables )

/*--------------------------------------------------------------------------*/

void MILPSolver::erase_cols( const std::vector< int > & del )
{
 if( del.empty() )
  return;

 // the matrix, if kept, is updated only if it is kept up to date [see
 // erase_rows()]
 const bool track = structure_tracked();
 if( ( ! matval.empty() ) && ( ! track ) )
  throw( std::logic_error(
             "MILPSolver::erase_cols: removing columns with the matrix kept "
             "is not implemented" ) );

 // the indices, sorted and distinct, are checked before anything changes
 for( std::size_t k = 0 ; k < del.size() ; ++k )
  if( ( del[ k ] < static_vars ) ||
      ( del[ k ] >= static_vars + int( idx_to_dvar.size() ) ) ||
      ( k && ( del[ k ] <= del[ k - 1 ] ) ) )
   throw( std::logic_error( "MILPSolver::erase_cols: a column that is not "
                            "after the static ones, or not sorted" ) );

 // the dictionaries [see erase_rows()]
 std::erase_if( dvar_to_idx , [ & del ]( const var_int & p ) {
  return( std::binary_search( del.begin() , del.end() , p.second ) );
  } );
 for( auto & p : dvar_to_idx )
  p.second -= below( del , p.second );
 erase_sorted( idx_to_dvar , del , static_vars );
 erase_sorted( dvar_to_bound , del , static_vars );

 // update the counter
 numcols -= int( del.size() );

 // update the bound vectors, if any
 if( ! lb.empty() ) {
  erase_sorted( lb , del , 0 );
  erase_sorted( ub , del , 0 );
  }

 // update the objective vectors, if any
 if( ! objective.empty() ) {
  erase_sorted( objective , del , 0 );
  if( ! q_objective.empty() )
   erase_sorted( q_objective , del , 0 );
  }

 // the type vector, which register_dynamic_variables() appends to
 if( ! xctype.empty() )
  erase_sorted( xctype , del , 0 );

 // the columns of the problem the back-end has last read
 if( f_prev_current )
  erase_sorted( v_prev_col , del , 0 );

 if( ! track )
  return;

 // the names and the columns of the matrix, as in erase_rows()
 for( auto j : del )
  if( std::size_t( j ) < colname.size() )
   delete[] colname[ j ];
 erase_sorted( colname , del , 0 );

 if( f_csc_colmap.empty() ) {
  f_csc_colmap.resize( f_csc_cols );
  std::iota( f_csc_colmap.begin() , f_csc_colmap.end() , 0 );
  }
 for( auto & c : f_csc_colmap )
  if( c >= 0 )
   c = std::binary_search( del.begin() , del.end() , c ) ? -1
       : c - below( del , c );
 f_alive_cols -= below( del , f_alive_cols );

 std::erase_if( f_pend_ents , [ & del ]( const PendingEntry & e ) {
  return( std::binary_search( del.begin() , del.end() , e.col ) ); } );
 for( auto & e : f_pend_ents )
  e.col -= below( del , e.col );

 f_changed |= kCols;

 }  // end( MILPSolver::erase_cols )

/*--------------------------------------------------------------------------*/

bool MILPSolver::queue_fits_in_place( void )
{
 if( ! std::isfinite( max_in_place_queue ) )
  return( true );

 // the entries of the problem, the matrix being compact [see
 // apply_pending_structure()]
 const double entries = double( matind.size() ) + numrows + numcols;
 const double limit = max_in_place_queue * entries;

 double count = 0;
 std::function< bool( const Modification * ) > add =
  [ & ]( const Modification * mod ) {
   if( auto gm = memo_cast< const GroupModification * >( mod ) ) {
    for( const auto & sub : gm->sub_Modifications() )
     if( ! add( sub.get() ) )
      return( false );
    return( true );
    }
   if( auto fvm = memo_cast< const FunctionModVars * >( mod ) )
    count += double( fvm->vars().size() );
   else
    count += 1;
   return( count <= limit );
   };

 FlagLock lck( f_mod_lock );
 for( const auto & mod : v_mod )
  if( ! add( mod.get() ) )
   return( false );
 return( true );

 }  // end( MILPSolver::queue_fits_in_place )

/*--------------------------------------------------------------------------*/

void MILPSolver::reset_pending_structure( void )
{
 f_csc_cols = f_alive_cols = numcols;
 f_csc_rows = f_alive_rows = numrows;
 f_csc_colmap.clear();
 f_csc_rowmap.clear();
 f_dirty_rows.clear();
 f_pend_ents.clear();
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::dirty_row( int i )
{
 if( i >= f_alive_rows )  // a row added in this queue, read whole anyway
  return;
 auto it = std::lower_bound( f_dirty_rows.begin() , f_dirty_rows.end() , i );
 if( ( it == f_dirty_rows.end() ) || ( *it != i ) )
  f_dirty_rows.insert( it , i );
 f_changed |= kRows;
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::apply_pending_structure( void )
{
 if( ( f_alive_cols == numcols ) && ( f_csc_cols == numcols ) &&
     ( f_alive_rows == numrows ) && ( f_csc_rows == numrows ) &&
     f_csc_colmap.empty() && f_csc_rowmap.empty() &&
     f_dirty_rows.empty() && f_pend_ents.empty() )
  return;  // nothing has changed in the matrix

 // the rows read whole: those added in this queue and those whose
 // coefficients have changed
 std::vector< char > whole( numrows , 0 );
 for( auto i : f_dirty_rows )
  whole[ i ] = 1;
 for( int i = f_alive_rows ; i < numrows ; ++i )
  whole[ i ] = 1;

 // the new entries, as ( column , row , value ): those of the rows read
 // whole, in the order of their LinearFunction, and those of the columns
 // added in the other rows
 struct Entry {
  int col;
  int row;
  double val;
  };
 std::vector< Entry > ext;
 ext.reserve( f_pend_ents.size() );
 for( const auto & e : f_pend_ents )
  if( ! whole[ e.row ] )
   ext.push_back( { e.col , e.row , e.val } );

 ColumnHint hint;
 for( int i = 0 ; i < numrows ; ++i ) {
  if( ! whole[ i ] )
   continue;
  auto con = constraint_with_index( i );
  auto lf = con ? memo_cast< const LinearFunction * >( con->get_function() )
                : nullptr;
  if( ! lf ) {  // not a linear row: the problem is loaded again
   f_reset = true;
   return;
   }
  for( const auto & [ v , coeff ] : lf->get_v_var() ) {
   const int j = index_of_variable( v , hint );
   if( j == Inf< int >() ) {  // not a column [see fill_columns_by_rows()]
    f_reset = true;
    return;
    }
   ext.push_back( { j , i , coeff * constraints_weight( v , con ) } );
   }
  }

 // sorted by column and then row, the occurrences of a Variable in a row
 // staying in their order, so that they are summed as by the load
 std::stable_sort( ext.begin() , ext.end() ,
		   []( const Entry & a , const Entry & b ) {
		    return( ( a.col < b.col ) ||
			    ( ( a.col == b.col ) && ( a.row < b.row ) ) );
		    } );

 // the column of the matrix each column of now comes from, -1 if new
 std::vector< int > orig( numcols , -1 );
 if( f_csc_colmap.empty() )
  std::iota( orig.begin() , orig.begin() + f_csc_cols , 0 );
 else
  for( int c = 0 ; c < f_csc_cols ; ++c )
   if( f_csc_colmap[ c ] >= 0 )
    orig[ f_csc_colmap[ c ] ] = c;

 // the new matrix, column by column: the entries kept, renumbered, merged
 // with the new ones, both sorted by row
 std::vector< int > nbeg( numcols + 1 );
 std::vector< int > ncnt( numcols );
 std::vector< int > nind;
 std::vector< double > nval;
 nind.reserve( matind.size() + ext.size() );
 nval.reserve( matind.size() + ext.size() );

 std::size_t e = 0;
 for( int j = 0 ; j < numcols ; ++j ) {
  const int start = nind.size();
  nbeg[ j ] = start;
  auto put = [ & ]( int r , double v ) {
   if( ( int( nind.size() ) > start ) && ( nind.back() == r ) )
    nval.back() += v;
   else {
    nind.push_back( r );
    nval.push_back( v );
    }
   };
  if( const int c = orig[ j ] ; c >= 0 )
   for( int k = matbeg[ c ] ; k < matbeg[ c ] + matcnt[ c ] ; ++k ) {
    const int r = f_csc_rowmap.empty() ? matind[ k ]
                                       : f_csc_rowmap[ matind[ k ] ];
    if( ( r < 0 ) || whole[ r ] )
     continue;
    for( ; ( e < ext.size() ) && ( ext[ e ].col == j ) &&
           ( ext[ e ].row < r ) ; ++e )
     put( ext[ e ].row , ext[ e ].val );
    put( r , matval[ k ] );
    }
  for( ; ( e < ext.size() ) && ( ext[ e ].col == j ) ; ++e )
   put( ext[ e ].row , ext[ e ].val );
  ncnt[ j ] = int( nind.size() ) - start;
  }
 nbeg[ numcols ] = nind.size();

 matbeg.swap( nbeg );
 matcnt.swap( ncnt );
 matind.swap( nind );
 matval.swap( nval );
 reset_pending_structure();

 // no basis nor certificate of the problem before fits this one
 f_bounds_only = false;
 f_cert.ready = false;
 f_cert_answer = 0;

 }  // end( MILPSolver::apply_pending_structure )

/*--------------------------------------------------------------------------*/

void MILPSolver::check_in_place( void )
{
 auto fail = [ this ]( const std::string & what ) {
  throw( std::logic_error( "MILPSolver::check_in_place: " + what +
                           " differs from that of a load" ) );
  };

 const auto nc = std::size_t( numcols );
 const auto nr = std::size_t( numrows );
 if( ( matbeg.size() != nc + 1 ) || ( matcnt.size() != nc ) ||
     ( lb.size() != nc ) || ( ub.size() != nc ) ||
     ( objective.size() != nc ) || ( q_objective.size() != nc ) ||
     ( xctype.size() != nc ) || ( colname.size() != nc ) ||
     ( rhs.size() != nr ) || ( sense.size() != nr ) ||
     ( rngval.size() != nr ) || ( rowname.size() != nr ) )
  fail( "a size of the arrays" );

 // the dictionaries against the Block: each dynamic row and column has its
 // index, which gives it back, and there are no others
 std::size_t ndr = 0 , ndc = 0;
 for( auto qb : v_BFS ) {
  for( const auto & group : qb->get_dynamic_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( [ & ]( FRowConstraint & con ) {
      if( m_cut_pool.count( & con ) )  // not a row of the model
       return;
      const int i = index_of_constraint( & con );
      if( ( i == Inf< int >() ) || ( constraint_with_index( i ) != & con ) )
       fail( "the index of a dynamic row" );
      ++ndr;
      } );
  for( const auto & group : qb->get_dynamic_variable_groups() )
   if( group )
    group->for_each_as< ColVariable >( [ & ]( ColVariable & var ) {
      const int j = index_of_variable( & var );
      if( ( j == Inf< int >() ) || ( variable_with_index( j ) != & var ) )
       fail( "the index of a dynamic column" );
      ++ndc;
      } );
  }
 if( ( ndr != idx_to_dcon.size() ) || ( ndc != idx_to_dvar.size() ) )
  fail( "the number of dynamic rows or columns" );

 // the matrix, by rows of the Block as fill_columns_by_rows() reads them
 std::vector< std::vector< std::pair< int , double > > > col( nc );
 for( int i = 0 ; i < numrows ; ++i ) {
  auto con = constraint_with_index( i );
  if( ! con )
   fail( "a row" );
  auto lf = memo_cast< const LinearFunction * >( con->get_function() );
  if( ! lf )
   continue;
  for( const auto & [ v , coeff ] : lf->get_v_var() ) {
   const int j = index_of_variable( v );
   if( j == Inf< int >() )
    continue;
   const double val = coeff * constraints_weight( v , con );
   if( ( ! col[ j ].empty() ) && ( col[ j ].back().first == i ) )
    col[ j ].back().second += val;
   else
    col[ j ].emplace_back( i , val );
   }
  }
 for( std::size_t j = 0 ; j < nc ; ++j ) {
  if( std::size_t( matcnt[ j ] ) != col[ j ].size() )
   fail( "the column " + std::to_string( j ) + " of the matrix" );
  for( std::size_t k = 0 ; k < col[ j ].size() ; ++k )
   if( ( matind[ matbeg[ j ] + k ] != col[ j ][ k ].first ) ||
       ( matval[ matbeg[ j ] + k ] != col[ j ][ k ].second ) )
    fail( "the column " + std::to_string( j ) + " of the matrix" );
  }

 // the sides, as read_row_sides() reads them
 for( int i = 0 ; i < numrows ; ++i ) {
  double lo , hi;
  row_bounds( *constraint_with_index( i ) , lo , hi );
  char sn = 'R';
  double rh = lo , rg = hi - lo;
  if( lo == hi ) { sn = 'E'; rh = hi; rg = 0; }
  else
   if( lo == -Inf< double >() ) { sn = 'L'; rh = hi; rg = 0; }
   else
    if( hi == Inf< double >() ) { sn = 'G'; rh = lo; rg = 0; }
  if( auto it = f_out_shift.find( constraint_with_index( i ) ) ;
      it != f_out_shift.end() )
   rh -= it->second;
  if( ( sense[ i ] != sn ) || ( rhs[ i ] != rh ) || ( rngval[ i ] != rg ) )
   fail( "the sides of the row " + std::to_string( i ) );
  }

 // the bounds and the types of the columns
 for( int j = 0 ; j < numcols ; ++j ) {
  auto var = variable_with_index( j );
  if( ! var )
   fail( "a column" );
  auto bd = MILPSolver::get_problem_bounds( *var );
  fix_bounds( *var , bd );
  if( ( lb[ j ] != bd[ 0 ] ) || ( ub[ j ] != bd[ 1 ] ) )
   fail( "the bounds of the column " + std::to_string( j ) );
  char t = 'C';
  if( var->is_integer() && ( ! relax_int_vars ) )
   t = ( var->is_unitary() && var->is_positive() ) ? 'B' : 'I';
  if( xctype[ j ] != t )
   fail( "the type of the column " + std::to_string( j ) );
  }

 // the Objective, scanned again in vectors of its own; the costs changed
 // by differences may differ from the sums in the last digits
 auto obj = std::move( objective );
 auto qobj = std::move( q_objective );
 auto ndq = std::move( ndq_objective );
 auto ndr_ = std::move( ndq_rowind );
 auto ndc_ = std::move( ndq_colind );
 const auto cv = constant_value;
 const auto nnzq = numnnzq;
 const auto out_vars = f_out_vars;
 const auto out_fun = f_out_fun;
 objective.assign( nc , 0 );
 q_objective.assign( nc , 0 );
 constant_value = 0;
 for( auto qb : v_BFS ) {
  if( is_objective_excluded( qb ) )
   continue;
  if( auto * fo = memo_cast< FRealObjective * >( qb->get_objective() ) ) {
   auto it = f_obj_weight.find( qb );
   scan_objective( fo , it == f_obj_weight.end() ? 1 : it->second );
   }
  }
 std::swap( obj , objective );
 std::swap( qobj , q_objective );
 ndq_objective = std::move( ndq );
 ndq_rowind = std::move( ndr_ );
 ndq_colind = std::move( ndc_ );
 constant_value = cv;
 numnnzq = nnzq;
 f_out_vars = out_vars;
 f_out_fun = out_fun;
 auto near = []( double a , double b ) {
  return( std::abs( a - b ) <=
          1e-9 * std::max( { 1.0 , std::abs( a ) , std::abs( b ) } ) );
  };
 for( std::size_t j = 0 ; j < nc ; ++j )
  if( ( ! near( objective[ j ] , obj[ j ] ) ) ||
      ( ! near( q_objective[ j ] , qobj[ j ] ) ) )
   fail( "the cost of the column " + std::to_string( j ) );

 }  // end( MILPSolver::check_in_place )

/*--------------------------------------------------------------------------*/

int MILPSolver::add_fake_cols( int n )
{
 const int first = numcols;
 if( n <= 0 )
  return( first );

 idx_to_dvar.insert( idx_to_dvar.end() , n , nullptr );
 dvar_to_bound.insert( dvar_to_bound.end() , n , nullptr );
 numcols += n;
 f_fake_cols += n;
 f_csc_track = false;  // the matrix does not follow them

 // the inert data, in the vectors that are kept [see is_backend_col()]
 if( ! lb.empty() ) {
  lb.insert( lb.end() , n , 0.0 );
  ub.insert( ub.end() , n , 0.0 );
  }
 if( ! objective.empty() ) {
  objective.insert( objective.end() , n , 0.0 );
  if( ! q_objective.empty() )
   q_objective.insert( q_objective.end() , n , 0.0 );
  }
 if( ! xctype.empty() )
  xctype.insert( xctype.end() , n , 'C' );

 return( first );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::add_fake_rows( int n )
{
 const int first = numrows;
 if( n <= 0 )
  return( first );

 idx_to_dcon.insert( idx_to_dcon.end() , n , nullptr );
 numrows += n;
 f_fake_rows += n;
 f_csc_track = false;  // the matrix does not follow them

 if( ! rhs.empty() ) {
  sense.insert( sense.end() , n , 'L' );
  rhs.insert( rhs.end() , n , Inf< double >() );
  rngval.insert( rngval.end() , n , 0.0 );
  }

 return( first );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::remove_fake_cols( std::vector< int > & idx )
{
 std::sort( idx.begin() , idx.end() );
 idx.erase( std::unique( idx.begin() , idx.end() ) , idx.end() );
 for( auto j : idx )
  if( ! is_fake_col( j ) )
   throw( std::invalid_argument( "MILPSolver::remove_fake_cols: column " +
                                 std::to_string( j ) + " is not fake" ) );

 erase_cols( idx );
 f_fake_cols -= int( idx.size() );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::remove_fake_rows( std::vector< int > & idx )
{
 std::sort( idx.begin() , idx.end() );
 idx.erase( std::unique( idx.begin() , idx.end() ) , idx.end() );
 for( auto i : idx )
  if( ! is_fake_row( i ) )
   throw( std::invalid_argument( "MILPSolver::remove_fake_rows: row " +
                                 std::to_string( i ) + " is not fake" ) );

 erase_rows( idx );
 f_fake_rows -= int( idx.size() );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::remove_dynamic_bound( const OneVarConstraint * con )
{
 // this Modification has nothing to do if these are empty
 if( lb.empty() )
  return;

 // note: this only works because remove_dynamic_constraint[ s ]() do *not*
 //       clear the removed OneVarConstraint, and therefore we can easily
 //       reconstruct which ColVariable it was about
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 int idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the ColVariable has been removed
  return;                   // is strange, but there is nothing to do

 auto bd = get_problem_bounds( * var );
 lb[ idx ] = bd[ 0 ];
 ub[ idx ] = bd[ 1 ];
 }

/*--------------------------------------------------------------------------*/

OneVarConstraint * * MILPSolver::column_bound_slot( const ColVariable * var )
{
 const int idx = index_of_variable( var );
 if( idx < static_vars )
  return( idx < int( svar_to_bound.size() ) ? & svar_to_bound[ idx ]
                                            : nullptr );
 if( idx - static_vars < int( dvar_to_bound.size() ) )
  return( & dvar_to_bound[ idx - static_vars ] );
 return( nullptr );  // not a column, Inf< int >() included
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::add_column_bound( const OneVarConstraint * con )
{
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ( ! var ) || ( ! is_mine( con->get_Block() ) ) )
  return;  // what is wrong, if anything, is said by add_dynamic_bound()

 auto slot = column_bound_slot( var );
 if( ! slot )
  return;

 // a bound that is there already, which a load after its addition has
 // found, is not recorded twice
 auto bound = const_cast< OneVarConstraint * >( con );
 auto it = m_more_bounds.find( var );
 if( ( *slot == bound ) ||
     ( ( it != m_more_bounds.end() ) &&
       ( std::find( it->second.begin() , it->second.end() , bound ) !=
         it->second.end() ) ) )
  return;

 // the new bound goes with the others of the variable; with the check on
 // SingleBound active, there must be none
 if( single_bound && *slot )
  throw( std::logic_error(
             "MILPSolver::add_column_bound: only a single "
             "OneVarConstraint can be associated to a variable when "
             "the option intSingleBound is set to 1" ) );

 if( *slot )
  m_more_bounds[ var ].push_back( bound );
 else
  *slot = bound;
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::remove_column_bound( const OneVarConstraint * con )
{
 // the removed OneVarConstraint is not clear()-ed until its Modification
 // dies [see remove_dynamic_bound()]
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )
  return;

 auto slot = column_bound_slot( var );
 if( ! slot )  // the ColVariable has been removed, its slot with it
  return;

 // the bound leaves the others of the variable: one of these, if any,
 // takes its place in the slot of the column
 auto it = m_more_bounds.find( var );
 if( *slot == con ) {
  *slot = nullptr;
  if( it != m_more_bounds.end() ) {
   *slot = it->second.back();
   it->second.pop_back();
   }
  }
 else
  if( it != m_more_bounds.end() )
   it->second.erase( std::remove( it->second.begin() , it->second.end() ,
                                  con ) , it->second.end() );

 if( ( it != m_more_bounds.end() ) && it->second.empty() )
  m_more_bounds.erase( it );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------- PARAMETERS -------------------------------*/
/*--------------------------------------------------------------------------*/

void MILPSolver::set_par( idx_type par , int value )
{
 if( par == intThrowReducedCostException ) {
  throw_reduced_cost_exception = bool( value );
  return;
  }
 if( par == intUseCustomNames ) {
  use_custom_names = bool( value );
  return;
  }
 if( par == intRelaxIntVars ) {
  relax_int_vars = value;
  return;
  }
 if( par == intSingleBound ) {
  single_bound = bool( value );
  return;
 }
 if( par == intConsModification ) {
  cons_modification = bool( value );
  return;
 }
 if( par == intCutSepPar ) {
  CutSepPar = (unsigned char)( value );
  return;
  }
 if( par == intMaxCutPasses ) {
  max_cut_passes = value;
  return;
  }
 if( par == intIPMFallback ) {
  ipm_fallback = std::max( value , 0 );
  return;
  }
 if( par == intFreeWorkspace ) {
  free_ws = ( value != 0 );
  return;
  }
 if( par == intCertifyBasis ) {
  certify_basis = std::max( value , 0 );
  return;
  }
 if( par == intSafeBound ) {
  safe_bound = ( value != 0 );
  return;
  }
 if( par == intReoptimize ) {
  reoptimize = ( value != 0 );
  return;
  }
 if( par == intHomogeneousDirection )  // accepted, and of no effect
  return;

 CDASolver::set_par( par, value );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::set_par( idx_type par , double value )
{
 if( par == dblObjRemovalTol ) {
  if( ( ! std::isfinite( value ) ) || ( value < 0 ) )
   throw( std::invalid_argument(
              "MILPSolver::set_par: dblObjRemovalTol must be finite and "
              "nonnegative" ) );
  obj_removal_tol = value;
  return;
  }

 if( par == dblKKTTol ) {
  if( std::isnan( value ) || ( value < 0 ) )
   throw( std::invalid_argument(
              "MILPSolver::set_par: dblKKTTol must be nonnegative" ) );
  kkt_tol = value;
  return;
  }

 if( par == dblIntFeasTol ) {
  if( std::isnan( value ) || ( value < 0 ) )
   throw( std::invalid_argument(
              "MILPSolver::set_par: dblIntFeasTol must be nonnegative" ) );
  int_feas_tol = value;
  return;
  }

 if( par == dblMaxInPlaceQueue ) {
  if( std::isnan( value ) || ( value < 0 ) )
   throw( std::invalid_argument(
          "MILPSolver::set_par: dblMaxInPlaceQueue must be nonnegative" ) );
  max_in_place_queue = value;
  return;
  }

 CDASolver::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::set_par( idx_type par , std::string && value )
{
 if( par == strProblemName ) {
  prob_name = std::move( value );
  return;
  }
 if( par == strOutputFile ) {
  output_file = std::move( value );
  return;
  }
 if( par == strWarmStartVariables ) {
  warmstart_variables = std::move( value );
  return;
  }
 if( par == strWarmStartSolution ) {
  warmstart_solution = std::move( value );
  return;
  }

 CDASolver::set_par( par, std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::set_par( idx_type par , std::vector< std::string > && value )
{
 // MILPSolver itself defines no vstr_par; the path-based ignore list
 // previously here (vstrMILPIgnSBlks) is now a typed
 // std::unordered_set<Block*> installed via Solver::set_excluded_blocks()
 CDASolver::set_par( par, std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

ThinComputeInterface::idx_type MILPSolver::get_num_int_par( void ) const {
 return( CDASolver::get_num_int_par() + intLastAlgParMILP - intLastParCDAS );
 }

ThinComputeInterface::idx_type MILPSolver::get_num_dbl_par( void ) const {
 return( CDASolver::get_num_dbl_par() + dblLastAlgParMILP - dblLastParCDAS );
 }

ThinComputeInterface::idx_type MILPSolver::get_num_str_par( void ) const {
 return( CDASolver::get_num_str_par() + strLastAlgParMILP - strLastParCDAS );
 }

ThinComputeInterface::idx_type MILPSolver::get_num_vstr_par( void ) const {
 return( CDASolver::get_num_vstr_par() + vstrLastAlgParMILP -
	 vstrLastParCDAS );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::get_dflt_int_par( idx_type par ) const
{
 if( par == intThrowReducedCostException )
  return( 0 );

 if( par == intUseCustomNames )
  return( 1 );

 if( par == intRelaxIntVars )
  return( 0 );

 if( par == intSingleBound )
  return( 0 );

 if( par == intConsModification )
  return( 1 );

 if( par == intCutSepPar )
  return( 0 );

 if( par == intMaxCutPasses )
  return( 1000 );

 if( par == intIPMFallback )
  return( 0 );

 if( par == intFreeWorkspace )
  return( 0 );

 if( par == intCertifyBasis )
  return( 0 );

 if( par == intSafeBound )
  return( 0 );

 if( par == intReoptimize )
  return( 1 );

 if( par == intHomogeneousDirection )
  return( 1 );

 return( CDASolver::get_dflt_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 if( par == dblObjRemovalTol )
  return( 1e-12 );

 if( par == dblKKTTol )
  return( 0 );

 if( par == dblIntFeasTol )
  return( 1e-5 );

 if( par == dblMaxInPlaceQueue )
  return( 0.1 );

 return( CDASolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPSolver::get_dflt_str_par( idx_type par ) const
{
 static const std::vector< std::string > vals = { "MILPSolver_prob", "" };
 if( par == strProblemName )
  return( vals[ 0 ] );

 if( par == strOutputFile )
  return( vals[ 1 ] );

 if( par == strWarmStartVariables )
  return( vals[ 1 ] );

 if( par == strWarmStartSolution )
  return( vals[ 1 ] );

 return( CDASolver::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< std::string > &
MILPSolver::get_dflt_vstr_par( idx_type par ) const
{
 // MILPSolver itself defines no vstr_par (see set_par(vstr) above)
 return( CDASolver::get_dflt_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int MILPSolver::get_int_par( idx_type par ) const
{
 if( par == intThrowReducedCostException )
  return( throw_reduced_cost_exception );

 if( par == intUseCustomNames )
  return( use_custom_names );

 if( par == intRelaxIntVars )
  return( relax_int_vars );

 if( par == intSingleBound )
  return( single_bound );

 if( par == intConsModification )
  return( cons_modification );

 if( par == intCutSepPar )
  return( CutSepPar );

 if( par == intMaxCutPasses )
  return( max_cut_passes );

 if( par == intIPMFallback )
  return( ipm_fallback );

 if( par == intFreeWorkspace )
  return( free_ws );

 if( par == intCertifyBasis )
  return( certify_basis );

 if( par == intSafeBound )
  return( safe_bound );

 if( par == intReoptimize )
  return( reoptimize );

 if( par == intHomogeneousDirection )
  return( 1 );

 return( CDASolver::get_int_par( par ) );
 }

/*--------------------------------------------------------------------------*/

double MILPSolver::get_dbl_par( idx_type par ) const
{
 if( par == dblObjRemovalTol )
  return( obj_removal_tol );

 if( par == dblKKTTol )
  return( kkt_tol );

 if( par == dblIntFeasTol )
  return( int_feas_tol );

 if( par == dblMaxInPlaceQueue )
  return( max_in_place_queue );

 return( CDASolver::get_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPSolver::get_str_par( idx_type par ) const
{
 if( par == strProblemName )
  return( prob_name );

 if( par == strOutputFile )
  return( output_file );

 if( par == strWarmStartVariables )
  return( warmstart_variables );

 if( par == strWarmStartSolution )
  return( warmstart_solution );

 return( CDASolver::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< std::string > &
MILPSolver::get_vstr_par( idx_type par ) const
{
 // MILPSolver itself defines no vstr_par (see set_par(vstr) above)
 return( CDASolver::get_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPSolver::int_par_str2idx( const std::string & name ) const
{
 if( name == "intThrowReducedCostException" )
  return( intThrowReducedCostException );

 if( name == "intUseCustomNames" )
  return( intUseCustomNames );

 if( name == "intRelaxIntVars" )
  return( intRelaxIntVars );

 if( name == "intSingleBound" )
  return( intSingleBound );

 if( name == "intConsModification" )
  return( intConsModification );

 if( name == "intCutSepPar" )
  return( intCutSepPar );

 if( name == "intMaxCutPasses" )
  return( intMaxCutPasses );

 if( name == "intHomogeneousDirection" )
  return( intHomogeneousDirection );

 if( name == "intIPMFallback" )
  return( intIPMFallback );

 if( name == "intFreeWorkspace" )
  return( intFreeWorkspace );

 if( name == "intCertifyBasis" )
  return( intCertifyBasis );

 if( name == "intSafeBound" )
  return( intSafeBound );

 if( name == "intReoptimize" )
  return( intReoptimize );

 return( CDASolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPSolver::int_par_idx2str( idx_type idx ) const
{
 static const std::vector< std::string > pars = {
  "intThrowReducedCostException" ,
  "intUseCustomNames" ,
  "intRelaxIntVars" ,
  "intSingleBound" ,
  "intConsModification" ,
  "intCutSepPar" ,
  "intMaxCutPasses" ,
  "intHomogeneousDirection" ,
  "intIPMFallback" ,
  "intFreeWorkspace" ,
  "intCertifyBasis" ,
  "intSafeBound" ,
  "intReoptimize" };
 if( idx == intThrowReducedCostException )
  return( pars[ 0 ] );

 if( idx == intUseCustomNames )
  return( pars[ 1 ] );

 if( idx == intRelaxIntVars )
  return( pars[ 2 ] );

 if( idx == intSingleBound )
  return( pars[ 3 ] );

 if( idx == intConsModification )
  return( pars[ 4 ] );

 if( idx == intCutSepPar )
  return( pars[ 5 ] );

 if( idx == intMaxCutPasses )
  return( pars[ 6 ] );

 if( idx == intHomogeneousDirection )
  return( pars[ 7 ] );

 if( idx == intIPMFallback )
  return( pars[ 8 ] );

 if( idx == intFreeWorkspace )
  return( pars[ 9 ] );

 if( idx == intCertifyBasis )
  return( pars[ 10 ] );

 if( idx == intSafeBound )
  return( pars[ 11 ] );

 if( idx == intReoptimize )
  return( pars[ 12 ] );

 return( CDASolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPSolver::dbl_par_str2idx( const std::string & name ) const
{
 if( name == "dblObjRemovalTol" )
  return( dblObjRemovalTol );

 if( name == "dblKKTTol" )
  return( dblKKTTol );

 if( name == "dblIntFeasTol" )
  return( dblIntFeasTol );

 if( name == "dblMaxInPlaceQueue" )
  return( dblMaxInPlaceQueue );

 return( CDASolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPSolver::dbl_par_idx2str( idx_type idx ) const {
 static const std::vector< std::string > names = { "dblObjRemovalTol" ,
						   "dblKKTTol" ,
						   "dblIntFeasTol" ,
						   "dblMaxInPlaceQueue" };
 if( ( idx >= dblObjRemovalTol ) && ( idx <= dblMaxInPlaceQueue ) )
  return( names[ idx - dblObjRemovalTol ] );

 return( CDASolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type MILPSolver::str_par_str2idx( const std::string & name ) const
{
 if( name == "strProblemName" )
  return( strProblemName );

 if( name == "strOutputFile" )
  return( strOutputFile );

 if( name == "strWarmStartVariables" )
  return( strWarmStartVariables );

 if( name == "strWarmStartSolution" )
  return( strWarmStartSolution );

 return( CDASolver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPSolver::str_par_idx2str( idx_type idx ) const
{
 static const std::vector< std::string > pars = { "strProblemName" ,
                                                  "strOutputFile" ,
                                                  "strWarmStartVariables" ,
                                                  "strWarmStartSolution" };
 if( idx == strProblemName )
  return( pars[ 0 ] );

 if( idx == strOutputFile )
  return( pars[ 1 ] );

 if( idx == strWarmStartVariables )
  return( pars[ 2 ] );

 if( idx == strWarmStartSolution )
  return( pars[ 3 ] );

 return( CDASolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type
MILPSolver::vstr_par_str2idx( const std::string & name ) const
{
 // MILPSolver itself defines no vstr_par (see set_par(vstr) above)
 return( CDASolver::vstr_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & MILPSolver::vstr_par_idx2str( idx_type idx ) const
{
 // MILPSolver itself defines no vstr_par (see set_par(vstr) above)
 return( CDASolver::vstr_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- DEBUG ---------------------------------*/
/*--------------------------------------------------------------------------*/

template< typename T >
std::string log_vector( const std::vector< T > & v , int limit ) {
 std::string temp_log = "[";
 for( auto i : v ) {
  temp_log += " " + std::to_string( i );
  if( --limit == 0 ) {
   temp_log += " ... ";
   break;
  }
 }
 temp_log += "]";
 return( temp_log );
 }

template<>
std::string log_vector( const std::vector< char > & v , int limit ) {
 std::string temp_log = "[";
 for( auto i : v ) {
  temp_log += " ";
  temp_log += i;
  if( --limit == 0 ) {
   temp_log += " ... ";
   break;
  }
 }
 temp_log += "]";
 return( temp_log );
 }

/*--------------------------------------------------------------------------*/

#ifdef MILPSolver_DEBUG

void MILPSolver::check_status( void )
{
 int v = 0;
 int c = 0;
 int sv = 0;
 int sc = 0;
 int svg = 0;
 int scg = 0;
 int dv = 0;
 int dc = 0;

 // ------------------ Count everything -------------------
 std::queue< Block * > Q;

 // Locking the Block, which is given back also if a Constraint or a
 // Variable is refused below
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  throw( std::runtime_error(
             "MILPSolver::check_status: unable to lock the Block" ) );

 Q.push( f_Block );
 while( ! Q.empty() ) {
  Block * q_Block = Q.front();
  Q.pop();

  for( auto * i : q_Block->get_nested_Blocks() )
   Q.push( i );

  for( const auto & group : q_Block->get_static_constraint_groups() ) {
   if( ( ! group ) || ( ! group->get_num_elements() ) )
    continue;   // an empty group says nothing about its type

   if( group->elements_are< FRowConstraint >() ) {
    const auto count = group->get_num_elements();
    if( count > 0 )
     // the dictionaries have one entry per run of contiguous elements
     scg += group->get_num_cells();

    c += count;
    sc += count;
    continue;
    }

   // if it's not FRowConstraint, accept any OneVarConstraint silently, and
   // any ConeConstraint, which is not a row
   if( group->elements_are< OneVarConstraint >() ||
       group->elements_are< ConeConstraint >() )
    continue;

   throw( std::invalid_argument(
              "MILPSolver::check_status: static Constraint is neither "
              "FRowConstraint nor OneVarConstraint" ) );
   }

  for( const auto & group : q_Block->get_dynamic_constraint_groups() ) {
   if( ( ! group ) || ( ! group->get_num_elements() ) )
    continue;   // an empty group says nothing about its type

   if( group->elements_are< FRowConstraint >() ) {
    c += group->get_num_elements();
    continue;
    }

   // if it's not FRowConstraint, accept any OneVarConstraint silently, and
   // any ConeConstraint, which is not a row
   if( group->elements_are< OneVarConstraint >() ||
       group->elements_are< ConeConstraint >() )
    continue;

   throw( std::invalid_argument(
              "MILPSolver::check_status: dynamic Constraint is neither "
              "FRowConstraint nor OneVarConstraint" ) );
   }

  dc = c - sc;

  for( const auto & group : q_Block->get_static_variable_groups() ) {
   if( ! group )
    continue;
   if( ! group->elements_are< ColVariable >() )
    throw( std::invalid_argument(
               "MILPSolver::check_status: not a ColVariable" ) );

   const auto count = group->get_num_elements();
   if( count > 0 )
    // the dictionaries have one entry per run of contiguous elements
    svg += group->get_num_cells();

   v += count;
   sv += count;
   }

  for( const auto & group : q_Block->get_dynamic_variable_groups() ) {
   if( ! group )
    continue;
   if( ! group->elements_are< ColVariable >() )
    throw( std::invalid_argument(
               "MILPSolver::check_status: not a ColVariable" ) );
   v += group->get_num_elements();
   }

  dv = v - sv;
 }

 // the quadratic rows, counted as load_problem() counts them, which those
 // added and removed in place [see takes_quad_rows()] must have kept
 int nq = 0;
 for( auto qb : v_BFS )
  for( auto groups : { & qb->get_static_constraint_groups() ,
                       & qb->get_dynamic_constraint_groups() } )
   for( const auto & group : *groups )
    if( group )
     group->for_each_as< FRowConstraint >( [ & nq ]( FRowConstraint & con ) {
       if( is_quad_function( con.get_function() ) )
        ++nq;
       } );

 // Unlock the Block
 lck.unlock();

 if( numquadrows != nq )
  DEBUG_LOG( "numquadrows is " << numquadrows << ", it should be " << nq
	     << std::endl );
 assert( numquadrows == nq );

 if( numcols != v + f_rsv_cols + f_fake_cols )
  DEBUG_LOG( "numcols is " << numcols << ", it should be " << v
	     << " plus " << f_rsv_cols + f_fake_cols
	     << " of the back-end" << std::endl );

 if( numrows != c + f_rsv_rows + f_fake_rows )
  DEBUG_LOG( "numrows is " << numrows << ", it should be " << c
	     << " plus " << f_rsv_rows + f_fake_rows
	     << " of the back-end" << std::endl );

 if( static_vars != sv )
  DEBUG_LOG( "static_vars is " << static_vars
                               << ", it should be " << sv << std::endl );

 if( static_cons != sc )
  DEBUG_LOG( "static_cons is " << static_cons
                               << ", it should be " << sc << std::endl );

 // ------------------ Svar dictionaries ------------------

 for( auto & i: idx_to_svar ) {
  auto j = std::find_if( svar_to_idx.begin(), svar_to_idx.end(),
                         [ & ]( auto & pair ) {
                          return( ( std::get< 1 >( pair ) == i.first ) &&
                                  ( std::get< 0 >( pair ) == i.second ) );
                         } );
  if( j == svar_to_idx.end() ) {
   DEBUG_LOG( "Element [" << i.first << ", " << i.second
                          << "] of idx_to_svar was not found in svar_to_idx"
                          << std::endl );
  }
 }

 for( auto & i: svar_to_idx ) {
  auto j = std::find_if( idx_to_svar.begin(), idx_to_svar.end(),
                         [ & ]( auto & pair ) {
                          return( ( std::get< 0 >( i ) == pair.second ) &&
                                  ( std::get< 1 >( i ) == pair.first ) );
                         } );
  if( j == idx_to_svar.end() ) {
   DEBUG_LOG( ", " << std::get< 1 >( i ) <<
                   "] of svar_to_idx was not found in idx_to_svar"
                   << std::endl );
  }
 }

 // a group has one entry per run of contiguous elements, hence at least one
 if( idx_to_svar.size() < svg ) {
  DEBUG_LOG( "Size of idx_to_svar is " << idx_to_svar.size()
                                       << ", it should be at least " << svg
                                       << std::endl );
 }

 if( svar_to_idx.size() < svg ) {
  DEBUG_LOG( "Size of svar_to_idx is " << svar_to_idx.size()
                                       << ", it should be at least " << svg
                                       << std::endl );
 }

 // ------------------ Dvar dictionaries ------------------

 for( auto & i: idx_to_dvar ) {
  if( ! i )
   continue;  // a column of the back-end
  auto j = std::find_if( dvar_to_idx.begin(), dvar_to_idx.end(),
                         [ & ]( auto & pair ) { return( pair.first == i ); } );
  if( j == dvar_to_idx.end() ) {
   DEBUG_LOG( "Element [" << i
                          << "] of idx_to_dvar was not found in dvar_to_idx"
                          << std::endl );
  }
 }

 for( auto & i: dvar_to_idx ) {
  auto j = std::find_if( idx_to_dvar.begin(), idx_to_dvar.end(),
                         [ & ]( auto & var ) { return( i.first == var ); } );
  if( j == idx_to_dvar.end() ) {
   DEBUG_LOG( "Element [" << i.first << ", " << i.second
                          << "] of dvar_to_idx was not found in idx_to_dvar"
                          << std::endl );
  }
 }

 if( idx_to_dvar.size() != dv + f_rsv_cols + f_fake_cols ) {
  DEBUG_LOG( "Size of idx_to_dvar is " << idx_to_dvar.size()
                                       << ", it should be "
                                       << dv + f_rsv_cols +
                                          f_fake_cols
                                       << std::endl );
 }

 if( dvar_to_idx.size() != dv ) {
  DEBUG_LOG( "Size of dvar_to_idx is " << dvar_to_idx.size()
                                       << ", it should be " << dv
                                       << std::endl );
 }

 // ------------------ Scon dictionaries ------------------

 for( auto & i: idx_to_scon ) {
  auto j = std::find_if( scon_to_idx.begin(), scon_to_idx.end(),
                         [ & ]( auto & pair ) {
                          return( ( std::get< 1 >( pair ) == i.first ) &&
                                  ( std::get< 0 >( pair ) == i.second ) );
                         } );
  if( j == scon_to_idx.end() ) {
   DEBUG_LOG( "Element [" << i.first << ", " << i.second
                          << "] of idx_to_scon was not found in scon_to_idx"
                          << std::endl );
  }
 }

 for( auto & i: scon_to_idx ) {
  auto j = std::find_if( idx_to_scon.begin(), idx_to_scon.end(),
                         [ & ]( auto & pair ) {
                          return( ( std::get< 0 >( i ) == pair.second ) &&
                                  ( std::get< 1 >( i ) == pair.first ) );
                         } );
  if( j == idx_to_scon.end() ) {
   DEBUG_LOG( ", " << std::get< 1 >( i )
                   << "] of scon_to_idx was not found in idx_to_scon"
                   << std::endl );
  }
 }

 // a group has one entry per run of contiguous elements, hence at least one
 if( idx_to_scon.size() < scg ) {
  DEBUG_LOG( "Size of idx_to_scon is " << idx_to_scon.size()
                                       << ", it should be at least " << scg
                                       << std::endl );
 }

 if( scon_to_idx.size() < scg ) {
  DEBUG_LOG( "Size of scon_to_idx is " << scon_to_idx.size()
                                       << ", it should be at least " << scg
                                       << std::endl );
 }

 // ------------------ Dcon dictionaries ------------------

 for( auto & i: idx_to_dcon ) {
  if( ! i )
   continue;  // a row of the back-end
  auto j = std::find_if( dcon_to_idx.begin(), dcon_to_idx.end(),
                         [ & ]( auto & pair ) { return( pair.first == i ); } );
  if( j == dcon_to_idx.end() ) {
   DEBUG_LOG( "Element [" << i
                          << "] of idx_to_dcon was not found in dcon_to_idx"
                          << std::endl );
  }
 }
 for( auto & i: dcon_to_idx ) {
  auto j = std::find_if( idx_to_dcon.begin(), idx_to_dcon.end(),
                         [ & ]( auto & con ) { return( i.first == con ); } );
  if( j == idx_to_dcon.end() ) {
   DEBUG_LOG( "Element [" << i.first << ", " << i.second
                          << "] of dcon_to_idx was not found in idx_to_dcon"
                          << std::endl );
  }
 }

 if( idx_to_dcon.size() != dc + f_rsv_rows + f_fake_rows ) {
  DEBUG_LOG( "Size of idx_to_dcon is " << idx_to_dcon.size()
                                       << ", it should be "
                                       << dc + f_rsv_rows +
                                          f_fake_rows
                                       << std::endl );
 }

 if( dcon_to_idx.size() != dc ) {
  DEBUG_LOG( "Size of dcon_to_idx is " << dcon_to_idx.size()
                                       << ", it should be " << dc
                                       << std::endl );
 }


 // ------------------ Check int_vars ------------------

 int actual_int_vars = 0;

 }

#endif // MILPSolver_DEBUG

/*--------------------------------------------------------------------------*/

bool MILPSolver::selected_Blocks( Configuration * solc , const char * who ,
                                  std::unordered_set< const Block * > & sel )
 const
{
 if( ( ! dynamic_cast< SimpleConfiguration< std::vector< int > > * >(
                                                                solc ) ) &&
     ( ! dynamic_cast< SimpleConfiguration< std::map< std::string ,
                                    Configuration * > > * >( solc ) ) )
  return( false );

 sel.clear();
 select_part( f_Block , solc , true , who , sel );
 return( true );
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::select_part( Block * block , Configuration * solc ,
                              bool top , const char * who ,
                              std::unordered_set< const Block * > & sel )
 const
{
 // all of block: the Block and its sub-Blocks, recursively
 auto all = [ & sel ]( Block * b , auto && self ) -> void {
  sel.insert( b );
  for( auto el : b->get_nested_Blocks() )
   self( el , self );
  };

 if( auto c = dynamic_cast< SimpleConfiguration< std::vector< int > > * >(
                                                                  solc ) ) {
  for( auto k : c->f_value ) {
   if( k == -1 ) {
    sel.insert( block );
    continue;
    }
   if( ( k < 0 ) || ( Index( k ) >= block->get_number_nested_Blocks() ) )
    throw( std::invalid_argument( std::string( who ) + ": invalid index " +
                                  std::to_string( k ) ) );
   all( block->get_nested_Block( k ) , all );
   }
  return;
  }

 if( auto m = dynamic_cast< SimpleConfiguration< std::map< std::string ,
                                    Configuration * > > * >( solc ) ) {
  // the Block chosen by classname() are read with their own Configuration;
  // below a Block chosen already the visit starts from its sub-Blocks,
  // which is where its own "meta" Configuration chooses
  auto pick = [ & ]( Block * b , Configuration * cb ) {
   select_part( b , cb , false , who , sel );
   };
  if( top )
   for_each_selected( block , m->f_value , pick );
  else
   for( auto el : block->get_nested_Blocks() )
    for_each_selected( el , m->f_value , pick );
  return;
  }

 all( block , all );  // nullptr, or any other Configuration: all of it
 }

/*--------------------------------------------------------------------------*/

void MILPSolver::write_var_solution( const std::vector< double > & x ,
                                     Configuration * solc )
{
 if( x.empty() )  // actually no solution passed
  return;         // silently return

 if( x.size() < get_numcols() )
  throw( std::invalid_argument(
             "MILPSolver::write_var_solution: x too short" ) );

 std::unordered_set< const Block * > sel;
 const bool part = selected_Blocks( solc , "MILPSolver::write_var_solution" ,
                                    sel );

 int col = 0;

 // a fixed ColVariable keeps its value: the one of the back-end may be off
 // it by the tolerance of the back-end, more than ColVariable::set_value()
 // accepts
 const auto put = []( ColVariable & v , double val ) {
  if( ! v.is_fixed() )
   v.set_value( val );
  };

 auto set = [ & x , & col , & put ]( ColVariable & v ) {
  put( v , x[ col++ ] );
  };

 // the columns of a Block not asked for are skipped a group at a time
 for( auto qb : v_BFS ) {
  const bool write = ( ! part ) || sel.count( qb );
  for( const auto & group : qb->get_static_variable_groups() )
   if( group ) {
    if( write )
     group->for_each_as< ColVariable >( set );
    else
     col += group->get_num_elements();
    }
  }

 // Dynamic columns are appended to the solver in modification-arrival order,
 // which is generally different from the block/BFS order above (for example,
 // when bundle cuts are added to different PolyhedralFunctionBlock-s over
 // time). idx_to_dvar is maintained in the actual solver-column order by
 // add_dynamic_variable() / remove_dynamic_variable(), so it is the only
 // reliable map for writing the dynamic part of the solution back.
 for( std::size_t i = 0 ; i < idx_to_dvar.size() ; ++i )
  if( idx_to_dvar[ i ] &&
      ( ( ! part ) || sel.count( idx_to_dvar[ i ]->get_Block() ) ) )
   put( *const_cast< ColVariable * >( idx_to_dvar[ i ] ) ,
        x[ static_vars + i ] );
 }  // end( MILPSolver::write_var_solution )

/*--------------------------------------------------------------------------*/

void MILPSolver::write_dual_solution( const std::vector< double > & pi ,
				      const std::vector< double > & rc ,
				      Configuration * solc , bool direction )
{
 f_rows_dual_written = false;

 // the multipliers of a solution have the sign of the sense already, those
 // of a direction are given as for a minimization whatever the sense, hence
 // in a maximization they change sign [see RowConstraint]
 const double sgn = objsense < 0 ? -1 : 1;
 const double dsgn = direction ? sgn : 1;

 std::unordered_set< const Block * > sel;
 const bool part = selected_Blocks( solc , "MILPSolver::write_dual_solution" ,
                                    sel );

 // handle dual variables, if any- - - - - - - - - - - - - - - - - - - - - -
 if( ! pi.empty() ) {  // there actually is a dual solution

  if( pi.size() < get_numrows() )
   throw( std::invalid_argument(
              "MILPSolver::write_dual_solution: pi too short" ) );

  // pi has a value for every row, the quadratic ones included, each back-end
  // putting there the multiplier of the row however it gets it
  int row = 0;

  auto set = [ & pi , & row , dsgn ]( FRowConstraint & c ) {
   c.set_dual( - dsgn * pi[ row++ ] );
   };

  /* The static rows are written in the block/BFS order they were loaded in,
   * which is the order of the running counter. */

  for( auto qb : v_BFS ) {
   const bool write = ( ! part ) || sel.count( qb );
   for( const auto & group : qb->get_static_constraint_groups() )
    if( group ) {
     if( write )
      group->for_each_as< FRowConstraint >( set );
     else
      if( group->get_num_elements() &&
          group->elements_are< FRowConstraint >() )
       row += group->get_num_elements();
     }
   }

  /* The dynamic rows are appended to the solver in modification-arrival
   * order, which is generally different from the block/BFS order the static
   * ones are written in, and they all come after the static ones: a running
   * counter walking the groups of each Block in turn would therefore hand a
   * dynamic row the dual of some static one, exactly as it did for the
   * dynamic columns [see write_var_solution()]. idx_to_dcon is the map kept
   * in the actual solver-row order, hence the one to read them off. */

  for( std::size_t i = 0 ; i < idx_to_dcon.size() ; ++i ) {
   auto c = const_cast< FRowConstraint * >( idx_to_dcon[ i ] );
   if( ( ! c ) || ( part && ( ! sel.count( c->get_Block() ) ) ) )
    continue;
   const std::size_t row = static_cons + i;
   if( row < pi.size() )
    c->set_dual( - dsgn * pi[ row ] );
   }

  f_rows_dual_written = true;
  }  // end( ! p.empty() )

 // handle reduced costs, if any - - - - - - - - - - - - - - - - - - - - - -
 if( rc.empty() )  // actually no reduced costs passed
  return;         // all done

 if( rc.size() < get_numcols() )
  throw( std::invalid_argument(
             "MILPSolver::write_dual_solution: rc too short" ) );

 int col = 0;

 std::vector< OneVarConstraint * > active_bounds;
 auto set_bound = [ this , & rc , & col , & active_bounds , sgn , dsgn ](
                                                         ColVariable & var ) {
  // the bounds of the column, kept up to date [see svar_to_bound]
  get_column_bounds( col , var , active_bounds );

  // bounds that will have the dual value set.
  OneVarConstraint * lhs_con = nullptr;
  OneVarConstraint * rhs_con = nullptr;

  auto var_lb = var.get_lb();
  auto var_ub = var.get_ub();

  const auto var_is_fixed = var.is_fixed();
  if( var_is_fixed ) {
   /* The Variable is fixed. There should be at least one OneVarConstraint
    * (for this Variable) whose lower and upper bounds are equal to the value
    * of this Variable. If such OneVarConstraint exists, the reduced cost of
    * this Variable will be dual of that OneVarConstraint. If there is no such
    * OneVarConstraint, the reduced cost of this variable will be lost. */
   var_lb = var.get_value();
   var_ub = var.get_value(); //REMOVE

   for( auto b : active_bounds ) {
    b->set_dual( 0 );
    if( ( ! b->is_relaxed() ) &&
	( b->get_lhs() == var_lb ) && ( b->get_rhs() == var_lb ) ) {
     lhs_con = b;
     rhs_con = b;
     }
    }

   assert( lhs_con == rhs_con );
   }
  else {  // a non-fixed Variable
   for( auto b: active_bounds ) {
    b->set_dual( 0 );
    if( b->is_relaxed() )  // not a bound of the problem
     continue;

    if( b->get_lhs() >= var_lb ) {
     var_lb = b->get_lhs();
     lhs_con = b;
     }

    if( b->get_rhs() <= var_ub ) {
     var_ub = b->get_rhs();
     rhs_con = b;
     }
    }
   }

  // the reduced cost at a lower bound is >= 0 in a minimization and <= 0 in
  // a maximization, hence the side is chosen by the sign of sgn * r
  const double r = dsgn * rc[ col ];
  if( lhs_con && ( sgn * r >= 0 ) )
   lhs_con->set_dual( - r );
  else
   if( rhs_con && ( sgn * r <= 0 ) )
    rhs_con->set_dual( - r );
   else
    // interior-point solutions carry sign noise up to the dual feasibility
    // tolerance on reduced costs: a tiny value of the "wrong" sign for the
    // only existing bound means 0, which the duals of all the active bounds
    // have just been set to, so only complain on a significant mismatch
    if( ( lhs_con || rhs_con ) && ( std::abs( rc[ col ] ) > 1e-6 ) )
     throw( std::logic_error(
	       "MILPSolver::write_dual_solution: invalid dual value" ) );

  if( throw_reduced_cost_exception ) {
    if( var_is_fixed && ( ! lhs_con ) && ( var_lb != 0 ) ) {
     // the Variable is fixed, but it has no associated OneVarConstraint
     // with both bounds equal to the value of the Variable

     throw( std::logic_error(
      "MILPSolver::write_dual_solution: variable with index " +
      std::to_string( col ) + " is fixed to " +
      std::to_string( var.get_value() ) + ", but it has no OneVarConstraint" +
      " with both bounds equal to the value of this variable." ) );
     }
    else
     if( ( ! var_is_fixed ) && ( ! lhs_con ) && ( ! rhs_con ) ) {
      // the Variable is not fixed, and it has no associated OneVarConstraint
      // an exception is thrown if it has a finite nonzero bound
      if( ( ( var_lb != 0 ) && ( std::abs( var_lb ) < Inf< double >() ) ) ||
	  ( ( var_ub != 0 ) && ( std::abs( var_ub ) < Inf< double >() ) ) )
       throw( std::logic_error(
                "MILPSolver::write_dual_solution: variable with index " +
		 std::to_string( col ) + " has no OneVarConstraint." ) );
      }
    }

   col += 1;  // update variable counter
   };

 // the static columns are in the block/BFS order they were loaded in, as
 // for the primal values [see write_var_solution()]
 for( auto qb : v_BFS ) {
  const bool write = ( ! part ) || sel.count( qb );
  for( const auto & group : qb->get_static_variable_groups() )
   if( group ) {
    if( write )
     group->for_each_as< ColVariable >( set_bound );
    else
     col += group->get_num_elements();
    }
  }

 // the dynamic columns all come after the static ones, in the order they
 // have been appended to the solver, which idx_to_dvar keeps: walking the
 // groups of each Block in turn would hand the reduced cost of a dynamic
 // column to a static one of the Block that follows
 for( std::size_t i = 0 ; i < idx_to_dvar.size() ; ++i ) {
  if( ( ! idx_to_dvar[ i ] ) ||
      ( part && ( ! sel.count( idx_to_dvar[ i ]->get_Block() ) ) ) )
   continue;
  col = int( static_vars + i );
  set_bound( * const_cast< ColVariable * >( idx_to_dvar[ i ] ) );
  }
 }  // end( MILPSolver::write_dual_solution )

/*--------------------------------------------------------------------------*/
/*----------------------- End File MILPSolver.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
