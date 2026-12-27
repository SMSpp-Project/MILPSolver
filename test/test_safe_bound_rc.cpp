/*--------------------------------------------------------------------------*/
/*---------------------- File test_safe_bound_rc.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a :MILPSolver with intSafeBound computes the safe bound when
 * the reduced costs of the back-end do not fit the OneVarConstraint of the
 * Block, i.e., when write_dual_solution() throws after it has written the
 * duals of the rows, out of which the bound is computed. The problem is
 *
 *     min  x + y
 *     s.t. y >= 2      (a FRowConstraint)
 *          x <= 5      (a OneVarConstraint with no lower side)
 *
 * with x non-negative and y free: the reduced cost 1 of x points to its
 * lower bound, which has no OneVarConstraint, first that of the sign of x
 * (optimum 2) and then the bound x >= 1 in the solver only, as a branching
 * would write it [see MILPSolver::put_State()] (optimum 3). In both cases
 * get_safe_bound() has to be finite and equal to the optimum, up to 1e-6,
 * and not above it. The Solvers are those of LPPar-safe-bound.txt,
 * CPXMILPSolver, GRBMILPSolver, HiGHSMILPSolver, SCIPMILPSolver and
 * DAQPMILPSolver with intSafeBound (LPCfg-safe-bound.txt, and
 * LPCfg-safe-bound-SCIP.txt with the duals of SCIP); one that is not in the
 * factory is skipped, and so is the second solve of one that does not
 * write the bound in the solver; the test is skipped (exit status 77) if
 * none of them is in the factory.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "OneVarConstraint.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

static AbstractBlock * make_problem( void )
{
 auto block = new OwnBlock;

 auto & x = * new std::vector< ColVariable >( 1 );
 x[ 0 ].set_type( ColVariable::kNonNegative , eNoMod );
 block->add_static_variable( x , "x" );
 owned( block->get_static_variable_groups() , & x );

 auto & y = * new std::vector< ColVariable >( 1 );
 block->add_static_variable( y , "y" );
 owned( block->get_static_variable_groups() , & y );

 auto & box = * new std::vector< BoxConstraint >( 1 );
 box[ 0 ].set_variable( & x[ 0 ] , eNoMod );
 box[ 0 ].set_lhs( - Inf< double >() , eNoMod );
 box[ 0 ].set_rhs( 5 , eNoMod );
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );

 auto & row = * new std::vector< FRowConstraint >( 1 );
 row[ 0 ].set_function( new LinearFunction(
			  { std::make_pair( & y[ 0 ] , 1.0 ) } ) , eNoMod );
 row[ 0 ].set_lhs( 2 , eNoMod );
 row[ 0 ].set_rhs( Inf< double >() , eNoMod );
 block->add_static_constraint( row , "row" );
 owned( block->get_static_constraint_groups() , & row );

 auto obj = new FRealObjective( block , new LinearFunction(
			  { std::make_pair( & x[ 0 ] , 1.0 ) ,
			    std::make_pair( & y[ 0 ] , 1.0 ) } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 return( block );
 }

/*--------------------------------------------------------------------------*/

static bool check( const std::string & what , MILPSolver * s ,
		   double opt )
{
 const auto st = s->compute();
 const double sb = s->get_safe_bound();
 const bool ok = ( st == Solver::kOK ) && std::isfinite( sb ) &&
                 ( sb <= opt + 1e-9 ) && ( std::abs( sb - opt ) <= 1e-6 );
 std::cout << what << ": status " << st << ", value " << s->get_var_value()
	   << ", safe bound " << sb << ( ok ? " -> OK" : " -> KO" )
	   << std::endl;
 return( ok );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string fn = "LPPar-safe-bound.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
					   Configuration::deserialize( fn ) );
 Block::Index there = 0;
 if( bsc )
  for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
   if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
    ++there;
 keep_available_Solvers( bsc , fn , std::max( there , Block::Index( 1 ) ) );

 auto b = make_problem();
 bsc->apply( b );
 bsc->clear();  // the clear()-ed BlockSolverConfig is for the cleanup

 int failures = 0;
 for( auto solver : b->get_registered_solvers() ) {
  auto s = static_cast< MILPSolver * >( solver );
  const std::string name = s->classname();

  // the lower bound of x is that of its sign
  if( ! check( name + " (sign of x)" , s , 2 ) )
   ++failures;

  // the bound x >= 1 in the solver only, x being the column 0
  MILPSolverState state;
  state.solver = name;
  state.bnd_col = { 0 };
  state.bnd_lb = { 1 };
  state.bnd_ub = { 5 };
  s->put_State( state );
  auto st = std::unique_ptr< State >( s->get_State() );
  auto ms = dynamic_cast< MILPSolverState * >( st.get() );
  if( ( ! ms ) || ms->bnd_col.empty() )
   std::cout << name << ": no bound in the solver only, skipped"
	     << std::endl;
  else
   if( ! check( name + " (x >= 1 in the solver)" , s , 3 ) )
    ++failures;
  }

 bsc->apply( b );
 delete bsc;
 delete b;

 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_safe_bound_rc.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
