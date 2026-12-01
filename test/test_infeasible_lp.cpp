/*--------------------------------------------------------------------------*/
/*----------------------- File test_infeasible_lp.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that HiGHSMILPSolver proves infeasible a badly scaled infeasible
 * LP, and that it reports a limit of its configuration as such.
 *
 * infeasible-lp.lp is the linearized representation of a sum of two
 * PolyhedralFunction, written by HiGHS itself, with 310 rows, 50 columns
 * and 15103 nonzeros, coefficients in [ 2e-4 , 1e+1 ]. On it the dual
 * simplex of HiGHS 1.16.0 can end with the model status Unknown, from the
 * previous basis and from scratch alike, where the floating point results
 * differ (e.g., under valgrind), and the interior point gives no
 * certificate of infeasibility; the primal simplex proves it, and
 * HiGHSMILPSolver tries it last [see run_primal_simplex()]. The test asks
 * for kInfeasible with the options of LPCfg-infeasible.txt, and for
 * kStopIter with the simplex stopped after 1 iteration by
 * LPCfg-infeasible-iter.txt: a limit of the configuration is not an answer
 * to try again.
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

#include "BlockSolverConfig.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the :MILPSolver of the test

static const std::string SolverName = "HiGHSMILPSolver";

/// the LP of the test

static const std::string Problem = "infeasible-lp.lp";

/// a case: the ComputeConfig and the status it has to give

struct Case {
 std::string config;
 int status;
 };

static const Case Cases[] = {
 { "LPCfg-infeasible.txt" , Solver::kInfeasible } ,
 { "LPCfg-infeasible-iter.txt" , Solver::kStopIter } };

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// solves the LP with the case and checks the status; true if it passes

static bool check( const Case & c )
{
 std::cout << SolverName << " on " << Problem << " with " << c.config
           << ": ";

 std::ifstream file( Problem );
 if( ! file ) {
  std::cout << "cannot open the problem -> KO" << std::endl;
  return( false );
  }

 std::unique_ptr< Configuration > cfg(
                               Configuration::deserialize( c.config ) );
 auto cc = dynamic_cast< ComputeConfig * >( cfg.get() );
 if( ! cc ) {
  std::cout << c.config << " is not a ComputeConfig -> KO" << std::endl;
  return( false );
  }

 auto block = std::make_unique< AbstractBlock >();
 block->load( file , 'L' );

 auto solver = Solver::new_Solver( SolverName );
 solver->set_ComputeConfig( cc );
 block->register_Solver( solver );

 const auto status = solver->compute();
 const bool passed = ( status == c.status );
 std::cout << "status " << status << ( passed ? " -> OK" : " -> KO" )
           << ", expected " << c.status << std::endl;

 block->unregister_Solver( solver );
 delete solver;
 return( passed );
 }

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

 bool passed = true;
 for( const auto & c : Cases )
  passed &= check( c );

 if( passed )
  std::cout << "All tests passed!!" << std::endl;
 else
  std::cout << "Shit happened!!" << std::endl;

 return( passed ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- File test_infeasible_lp.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
