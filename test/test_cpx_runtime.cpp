/*--------------------------------------------------------------------------*/
/*------------------------ File test_cpx_runtime.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks CPXMILPSolver built with MILPSolver_CPLEX_RUNTIME, where it opens
 * the library of CPLEX when it is used [see CPXMILPSolverAPI.h]: the
 * factory has it, also where there is no CPLEX; there,
 * Solver::has_Solver() says that it is not there [see SMSpp_set_usable()],
 * and constructing it throws std::runtime_error with a message that says
 * why.
 *
 * Where the library of CPLEX is there the test has nothing to check (the
 * others solve with CPXMILPSolver), and it exits with 77, the status ctest
 * reads as "skipped".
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
#include <memory>
#include <stdexcept>
#include <string>

#include "Solver.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 const bool usable = Solver::has_Solver( "CPXMILPSolver" );

 const auto names = Solver::get_factory_names();
 if( std::find( names.begin() , names.end() , "CPXMILPSolver" ) ==
     names.end() ) {
  std::cerr << "test_cpx_runtime: CPXMILPSolver is not in the factory"
	    << std::endl;
  return( 1 );
  }

 if( usable ) {
  std::cout << "test_cpx_runtime: the library of CPLEX is there, nothing "
               "to check" << std::endl;
  return( 77 );
  }

 try {
  std::unique_ptr< Solver > s( Solver::new_Solver( "CPXMILPSolver" ) );
  std::cerr << "test_cpx_runtime: CPXMILPSolver is constructed, but "
               "Solver::has_Solver() says that it is not there" << std::endl;
  return( 1 );
  }
 catch( const std::runtime_error & e ) {
  const std::string what( e.what() );
  std::cout << "test_cpx_runtime: " << what << std::endl;
  if( what.find( "no library of CPLEX" ) != std::string::npos )
   return( 0 );
  }

 std::cerr << "test_cpx_runtime: the error is not the one of a missing "
              "library of CPLEX" << std::endl;
 return( 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_cpx_runtime.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
