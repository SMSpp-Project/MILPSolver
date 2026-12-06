/*--------------------------------------------------------------------------*/
/*-------------------- File test_optimal_infeasible.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that HiGHSMILPSolver gives a solution whenever it answers kOK on
 * an LP that HiGHS calls optimal with a solution that is not primal
 * feasible.
 *
 * optimal-infeasible.lp is the LP of a stage of an SDDPBlock whose stages
 * are UCBlock, written by HiGHS itself, with 5325 rows, 12337 columns and
 * 21201 nonzeros, sides up to 2e+10 and bounds up to 4e+09. On it the dual
 * simplex of HiGHS ends with a primal infeasibility above the tolerance,
 * and HiGHS turns the status Unknown into Optimal by its relative
 * tolerances while the primal solution is not feasible, hence there is no
 * solution for has_var_solution() to report. HiGHSMILPSolver solves such an
 * LP again [see guts_of_compute()]: the test asks for kOK and a solution,
 * or for a status that is not kOK, never for kOK and no solution.
 *
 * If HiGHSMILPSolver is not in the build the test exits with 77, the status
 * ctest reads as "skipped" [see test_common.h].
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <fstream>
#include <iostream>
#include <memory>
#include <string>

#include "AbstractBlock.h"

#include "Solver.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the :MILPSolver of the test

static const std::string SolverName = "HiGHSMILPSolver";

/// the LP of the test

static const std::string Problem = "optimal-infeasible.lp";

/*--------------------------------------------------------------------------*/
/*-------------------------------- MAIN ------------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 if( ! Solver::has_Solver( SolverName ) ) {
  std::cout << SolverName << " is not in this build, nothing to check"
            << std::endl;
  return( 77 );
  }

 std::cout << SolverName << " on " << Problem << ": ";

 std::ifstream file( Problem );
 if( ! file ) {
  std::cout << "cannot open the problem -> KO" << std::endl;
  return( 1 );
  }

 auto block = std::make_unique< AbstractBlock >();
 block->load( file , 'L' );

 auto solver = Solver::new_Solver( SolverName );
 block->register_Solver( solver );

 const auto status = solver->compute();
 const bool solution = solver->has_var_solution();
 const bool passed = ( status != Solver::kOK ) || solution;
 std::cout << "status " << status << ( solution ? " with" : " without" )
           << " a solution" << ( passed ? " -> OK" : " -> KO" ) << std::endl;

 block->unregister_Solver( solver );
 delete solver;

 if( passed )
  std::cout << "All tests passed!!" << std::endl;
 else
  std::cout << "Shit happened!!" << std::endl;

 return( passed ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- File test_optimal_infeasible.cpp --------------------*/
/*--------------------------------------------------------------------------*/
