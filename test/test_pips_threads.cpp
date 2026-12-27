/*--------------------------------------------------------------------------*/
/*----------------------- File test_pips_threads.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that PIPSMILPSolver sets the OpenMP threads of its intMaxThread
 * [see QPCfg-threads.txt] only for the load and the solve, and puts back
 * the number that the calling thread had: the thread asks for 3 threads,
 * the Solver solves
 *
 *     min  - x   s.t.  x <= 5 ,  x >= 0
 *
 * (in the only sub-Block of a root Block, as PIPSMILPSolver needs one) with
 * a budget of 4 threads, and afterwards omp_get_max_threads() has to be 3
 * again, while the value has to be - 5. The test is skipped (exit status
 * 77) if the build has no PIPSMILPSolver.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <omp.h>

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "Solver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 if( ! Solver::has_Solver( "PIPSMILPSolver" ) ) {
  std::cout << "no PIPSMILPSolver in this build" << std::endl;
  return( 77 );
  }

 auto block = new OwnBlock;
 auto sub = new OwnBlock( block );
 auto x = new std::vector< ColVariable >( 1 );
 x->front().set_type( ColVariable::kNonNegative , eNoMod );
 sub->add_static_variable( * x , "x" );
 owned( sub->get_static_variable_groups() , x );
 auto row = new std::vector< FRowConstraint >( 1 );
 row->front().set_function( new LinearFunction(
		     LinearFunction::v_coeff_pair{ { & x->front() , 1.0 } } ) ,
			    eNoMod );
 row->front().set_lhs( - Inf< double >() , eNoMod );
 row->front().set_rhs( 5 , eNoMod );
 sub->add_static_constraint( * row , "row" );
 owned( sub->get_static_constraint_groups() , row );
 auto obj = new FRealObjective( sub , new LinearFunction(
		    LinearFunction::v_coeff_pair{ { & x->front() , -1.0 } } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 sub->set_objective( obj , eNoMod );
 block->add_nested_Block( sub );
 auto robj = new FRealObjective( block , new LinearFunction() );
 robj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( robj , eNoMod );

 auto s = Solver::new_Solver( "PIPSMILPSolver" );
 auto c = Configuration::deserialize( "QPCfg-threads.txt" );
 auto cc = dynamic_cast< ComputeConfig * >( c );
 if( ! cc ) {
  std::cout << "QPCfg-threads.txt is not a ComputeConfig -> KO" << std::endl;
  delete c;
  delete s;
  delete block;
  return( 1 );
  }
 s->set_ComputeConfig( cc );
 delete cc;
 block->register_Solver( s );

 omp_set_num_threads( 3 );
 const int status = s->compute();
 const double value = s->get_var_value();
 const int after = omp_get_max_threads();

 const bool ok = ( status == Solver::kOK ) &&
		 ( std::abs( value + 5 ) <= 1e-6 ) && ( after == 3 );
 std::cout << "PIPSMILPSolver: status " << status << ", value " << value
	   << ", OpenMP threads of the caller " << after << " against 3"
	   << ( ok ? " -> OK" : " -> KO" ) << std::endl;

 block->unregister_Solver( s );
 delete s;
 delete block;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_pips_threads.cpp --------------------*/
/*--------------------------------------------------------------------------*/
