/*--------------------------------------------------------------------------*/
/*------------------------ File test_check_lock.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that MILPSolver::compute() keeps the Block lock()-ed for the whole
 * solve when the back-end may set check_tol, whose check of the optimality
 * conditions writes the solution in the Block [see
 * MILPSolver::may_check_solution()], and only read_lock()-s it for the load
 * otherwise. A HiGHSMILPSolver, which may set check_tol on a continuous QP
 * [see HiGHSMILPSolver::QPWorkaround], is asked, while it solves, whether
 * its Block is owned by it: on min x^2 + x s.t. x <= 5 it must be, on
 * min -x s.t. x <= 5, 0 <= x <= 1 it must not, and both must be solved at
 * their optimal value (-0.25 and -1). Each is then solved again with
 * check_tol set after the solve, as HiGHSMILPSolver does when it does not
 * trust the solution: the check must run, on the LP under the lock that
 * compute() takes for it, and leave the Block unlocked.
 *
 * The test is built where HiGHS is, the HiGHSMILPSolver being derived.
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
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "HiGHSMILPSolver.h"

#include "LinearFunction.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------------- TEST BACK-END -------------------------------*/
/*--------------------------------------------------------------------------*/

/// a HiGHSMILPSolver that records whether it owns its Block while it solves

class ProbeHiGHSMILPSolver : public HiGHSMILPSolver {

 public:

 bool owned = false;  ///< whether the Block was owned in the last solve

 bool force = false;  ///< whether check_tol is set after the solve

 protected:

 int guts_of_compute( void ) override {
  owned = f_Block->is_owned_by( f_id );
  const int sts = HiGHSMILPSolver::guts_of_compute();
  if( force )
   check_tol = std::max( check_tol , 1e-6 );
  return( sts );
  }
 };

/*--------------------------------------------------------------------------*/
/*------------------------------- GLOBALS ----------------------------------*/
/*--------------------------------------------------------------------------*/

static int failures = 0;  ///< the number of failed checks

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 std::cout << what << ( ok ? " -> OK" : " -> KO" ) << std::endl;
 if( ! ok )
  ++failures;
 }

/*--------------------------------------------------------------------------*/
/// min x^2 + x (quad) or -x with 0 <= x <= 1 (not quad), s.t. x <= 5

static AbstractBlock * make_problem( bool quad )
{
 auto blk = new OwnBlock;
 auto x = new std::vector< ColVariable >( 1 );
 if( ! quad )
  x->front().set_type( ColVariable::kPosUnitary , eNoMod );
 blk->add_static_variable( *x , "x" );
 owned( blk->get_static_variable_groups() , x );

 auto cap = new std::vector< FRowConstraint >( 1 );
 cap->front().set_function( new LinearFunction(
			       LinearFunction::v_coeff_pair{ { & x->front() ,
								1.0 } } ) );
 cap->front().set_lhs( - Inf< double >() );
 cap->front().set_rhs( 5 );
 blk->add_static_constraint( *cap , "cap" );
 owned( blk->get_static_constraint_groups() , cap );

 Function * f;
 if( quad )
  f = new DQuadFunction( DQuadFunction::v_coeff_triple{
			   { & x->front() , 1.0 , 1.0 } } );
 else
  f = new LinearFunction( LinearFunction::v_coeff_pair{
			    { & x->front() , -1.0 } } );
 auto o = new FRealObjective( blk , f );
 o->set_sense( Objective::eMin , eNoMod );
 blk->set_objective( o , eNoMod );

 return( blk );
 }

/*--------------------------------------------------------------------------*/

static void test( bool quad , bool force )
{
 std::unique_ptr< AbstractBlock > blk( make_problem( quad ) );
 auto s = new ProbeHiGHSMILPSolver;
 s->set_par( Solver::intLogVerb , 0 );
 s->force = force;
 blk->register_Solver( s );

 const int sts = s->compute();
 const double opt = quad ? -0.25 : -1;
 const bool solved = ( sts == Solver::kOK ) &&
                     ( std::abs( s->get_var_value() - opt ) < 1e-6 );
 const std::string what = std::string( quad ? "continuous QP" : "LP" ) +
                          ( force ? ", check_tol set" : "" );
 check( solved , what + ": status " + std::to_string( sts ) );
 check( s->owned == quad , what + ": Block " +
	( s->owned ? "" : "not " ) + "owned in the solve" );
 if( force ) {
  const bool checked = ! std::isnan( s->get_kkt_residuals()[ 0 ] );
  check( checked , what + ": solution checked" );
  static const int other = 0;  // somebody else
  const bool free = blk->lock( & other );
  if( free )
   blk->unlock( & other );
  check( free , what + ": Block unlocked after compute()" );
  }

 blk->unregister_Solver( s );
 delete s;
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 try {
  for( bool force : { false , true } ) {
   test( true , force );
   test( false , force );
   }
  }
 catch( std::exception & e ) {
  std::cout << "exception: " << e.what() << " -> KO" << std::endl;
  ++failures;
  }

 if( failures )
  std::cout << "Shit happened!!" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_check_lock.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
