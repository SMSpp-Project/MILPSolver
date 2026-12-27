/*--------------------------------------------------------------------------*/
/*------------------------ File test_grb_runtime.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks GRBMILPSolver built with MILPSolver_GUROBI_RUNTIME, where it opens
 * the library of Gurobi when it is used [see GRBMILPSolverAPI.h]: the
 * factory has it, also where there is no Gurobi; there,
 * Solver::has_Solver() says that it is not there [see SMSpp_set_usable()],
 * and constructing it throws std::runtime_error with a message that says
 * why.
 *
 * Where the library of Gurobi is there the test has nothing to check (the
 * others solve with GRBMILPSolver), and it exits with 77, the status ctest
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
 const bool usable = Solver::has_Solver( "GRBMILPSolver" );

 const auto names = Solver::get_factory_names();
 if( std::find( names.begin() , names.end() , "GRBMILPSolver" ) ==
     names.end() ) {
  std::cerr << "test_grb_runtime: GRBMILPSolver is not in the factory"
	    << std::endl;
  return( 1 );
  }

 if( usable ) {
  std::cout << "test_grb_runtime: the library of Gurobi is there, nothing "
               "to check" << std::endl;
  return( 77 );
  }

 try {
  std::unique_ptr< Solver > s( Solver::new_Solver( "GRBMILPSolver" ) );
  std::cerr << "test_grb_runtime: GRBMILPSolver is constructed, but "
               "Solver::has_Solver() says that it is not there" << std::endl;
  return( 1 );
  }
 catch( const std::runtime_error & e ) {
  const std::string what( e.what() );
  std::cout << "test_grb_runtime: " << what << std::endl;
  if( what.find( "no library of Gurobi" ) != std::string::npos )
   return( 0 );
  }

 std::cerr << "test_grb_runtime: the error is not the one of a missing "
              "library of Gurobi" << std::endl;
 return( 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_grb_runtime.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
