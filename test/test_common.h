/*--------------------------------------------------------------------------*/
/*------------------------- File test_common.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * What the testers of this module share: a configuration of this directory
 * names the four `:MILPSolver` backends, whichever of them a build has, and
 * keep_available_Solvers() takes out of it the ones that are not there before
 * it is applied, so that a tester runs with what the machine offers rather
 * than with the one whose name happens to be first in the file.
 *
 * A tester needing more backends than the build has cannot compare anything:
 * it has nothing to do rather than something to fail, and exits with 77, the
 * status ctest reads as "skipped" [see SKIP_RETURN_CODE in CMakeLists.txt].
 *
 * An AbstractBlock deletes neither the Objective given to it nor a container
 * it has not been told how to dispose of: OwnBlock and owned() tell it to.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __MILPSolver_test_common
 #define __MILPSolver_test_common

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "AbstractBlock.h"
#include "BlockSolverConfig.h"
#include "Objective.h"
#include "Solver.h"

#include <cstdlib>
#include <iostream>
#include <string>

/*--------------------------------------------------------------------------*/
/*----------------------------- FUNCTIONS ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// keeps of \p bsc the first \p wanted Solver this build has
/** Takes out of \p bsc the Solver that Solver::has_Solver() says cannot be
 * used, i.e., whose name is not in the factory or whose back-end has not
 * its library or its license here, keeps the first \p wanted of those
 * left, each with the ComputeConfig that goes with it, and returns how many
 * there are. Since the ComputeConfig are
 * positional, the entry of a Solver that goes has to go with it, which is why
 * remove_ComputeConfig() is what takes a name out.
 *
 * If fewer than \p wanted are left the run is given up with the status 77,
 * \p fn being said in the message so that the log tells which configuration
 * asked for what the machine does not have. */

inline SMSpp_di_unipi_it::Block::Index keep_available_Solvers(
			       SMSpp_di_unipi_it::BlockSolverConfig * bsc ,
			       const std::string & fn ,
			       SMSpp_di_unipi_it::Block::Index wanted = 1 )
{
 using namespace SMSpp_di_unipi_it;

 if( ! bsc ) {
  std::cerr << "Error: " << fn << " is not a BlockSolverConfig" << std::endl;
  exit( 1 );
  }

 const auto asked = bsc->num_ComputeConfig();

 for( Block::Index i = asked ; i-- ; )
  if( ! Solver::has_Solver( bsc->get_SolverName( i ) ) )
   bsc->remove_ComputeConfig( i );

 // what is left beyond the ones that are wanted is not attached: a Solver
 // that nobody computes would only cost the time of building its matrix
 while( bsc->num_ComputeConfig() > wanted )
  bsc->remove_ComputeConfig( bsc->num_ComputeConfig() - 1 );

 const auto left = bsc->num_ComputeConfig();

 if( left < wanted ) {
  std::cerr << "this build has " << left << " of the " << asked
	    << " :MILPSolver that " << fn << " names, and this test needs "
	    << wanted << ": nothing to do" << std::endl;
  exit( 77 );
  }

 for( Block::Index i = 0 ; i < left ; ++i )
  std::cout << "using " << bsc->get_SolverName( i ) << std::endl;

 return( left );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASSES -----------------------------------*/
/*--------------------------------------------------------------------------*/
/// an AbstractBlock that deletes its Objective, which an AbstractBlock does
/// not do with one given to it by set_objective() [see Block::set_objective()]

class OwnBlock : public SMSpp_di_unipi_it::AbstractBlock {
 public:
 explicit OwnBlock( SMSpp_di_unipi_it::Block * father = nullptr )
  : AbstractBlock( father ) {}
 ~OwnBlock() override {
  const auto obj = get_objective();
  reset_objective();
  delete obj;
  }
 };

/*--------------------------------------------------------------------------*/
/// tells the Block whose groups are \p groups that the container \p c of
/// the last of them is its own, which it then deletes [see
/// BaseGroup::set_storage_deleter()]

template< class C >
inline void owned( const SMSpp_di_unipi_it::Vec_Group & groups , C * c )
{
 groups.back()->set_storage_deleter( [ c ]( void ) { delete c; } );
 }

/*--------------------------------------------------------------------------*/

#endif  /* __MILPSolver_test_common */

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_common.h -----------------------------*/
/*--------------------------------------------------------------------------*/
