/*--------------------------------------------------------------------------*/
/*------------------------ File test_msk_license.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks MOSEKMILPSolver where MOSEK is there and its license is not, which
 * ctest makes so by giving MOSEKLM_LICENSE_FILE a file that does not exist
 * [see CMakeLists.txt]: Solver::has_Solver() says that MOSEKMILPSolver
 * cannot be used [see MOSEKMILPSolver::static_initialization()], so that
 * the other tests pass over it, while constructing one still works and a
 * solve of the LP
 *
 *     min x  s.t.  1 <= x <= 2
 *
 * returns kError with no solution, not an exception.
 *
 * Where the build has no MOSEKMILPSolver the test has nothing to check, and
 * it exits with 77, the status ctest reads as "skipped".
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "Solver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::string name = "MOSEKMILPSolver";
 const bool usable = Solver::has_Solver( name );

 const auto names = Solver::get_factory_names();
 if( std::find( names.begin() , names.end() , name ) == names.end() ) {
  std::cout << "test_msk_license: " << name << " is not in this build, "
               "nothing to check" << std::endl;
  return( 77 );
  }

 int failures = 0;
 if( usable ) {
  std::cerr << "test_msk_license: Solver::has_Solver() says that " << name
	    << " can be used with no license" << std::endl;
  ++failures;
  }

 auto block = new AbstractBlock;
 auto & x = * new std::vector< ColVariable >( 1 );
 block->add_static_variable( x , "x" );
 owned( block->get_static_variable_groups() , & x );
 auto & box = * new std::vector< BoxConstraint >( 1 );
 box[ 0 ].set_variable( & x[ 0 ] );
 box[ 0 ].set_lhs( 1 );
 box[ 0 ].set_rhs( 2 );
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );
 LinearFunction::v_coeff_pair cost = { { & x[ 0 ] , 1 } };
 auto o = new FRealObjective( block ,
			      new LinearFunction( std::move( cost ) ) );
 o->set_sense( Objective::eMin , eNoMod );
 block->set_objective( o , eNoMod );

 auto s = Solver::new_Solver( name );
 block->register_Solver( s );
 const int status = s->compute();
 const bool sol = s->has_var_solution();
 std::cout << "test_msk_license: " << name << " solves with status "
	   << status << ( sol ? ", with" : ", with no" ) << " solution"
	   << std::endl;
 if( ( status != Solver::kError ) || sol ) {
  std::cerr << "test_msk_license: the status is not kError with no "
               "solution" << std::endl;
  ++failures;
  }

 block->unregister_Solver( s );
 delete s;
 delete block;
 delete o;

 std::cout << ( failures ? "KO" : "OK" ) << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_msk_license.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
