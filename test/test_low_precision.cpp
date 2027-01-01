/*--------------------------------------------------------------------------*/
/*---------------------- File test_low_precision.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks what MILPSolver::compute() makes of a continuous problem that the
 * back-end solves with no proof of optimality (kLowPrecision). The
 * back-end is a MILPSolver whose guts_of_compute() answers kLowPrecision
 * with a given gap [see MILPSolver::low_precision_gap()], and kOK or
 * kLowPrecision with another gap if it is solved once more [see
 * MILPSolver::low_precision_retry()], at a value 100 with dblRelAcc 1e-6,
 * i.e., a gap of 1e-4 allowed:
 *
 * - gap 5e-5: kOK, not solved again;
 * - gap 1, solved again with kOK: kOK, solved again once, the change of
 *   the retry given back;
 * - gap 1, solved again with gap 5e-5: kOK;
 * - gap 1, solved again with gap 1: kLowPrecision;
 * - gap 1, nothing to change for a retry: kLowPrecision, not solved again;
 * - no gap: kLowPrecision;
 * - gap 1 with dblAbsAcc 2: kOK.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iostream>
#include <limits>

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "MILPSolver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
// a back-end that answers what it is told to

class LowPrecisionSolver : public MILPSolver {
 public:
 int first = kLowPrecision;   // the answer of the first solve
 int second = kOK;            // the answer of the solve after the retry
 double gap1 = 0;             // the gap of the first answer
 double gap2 = 0;             // the gap of the second answer
 bool can_retry = true;       // whether there is something to change
 double rel = 1e-6;
 double abs = std::numeric_limits< double >::infinity();
 int solves = 0;              // guts_of_compute() calls
 int changed = 0;             // what the retry has changed and not given back

 using MILPSolver::get_dbl_par;

 double get_dbl_par( idx_type par ) const override {
  if( par == dblRelAcc )
   return( rel );
  if( par == dblAbsAcc )
   return( abs );
  return( MILPSolver::get_dbl_par( par ) );
  }

 OFValue get_var_value( void ) override { return( 100 ); }

 protected:
 int guts_of_compute( void ) override {
  return( sol_status = ( ++solves == 1 ) ? first : second );
  }

 double low_precision_gap( void ) override {
  return( solves == 1 ? gap1 : gap2 );
  }

 bool low_precision_retry( bool set ) override {
  if( ! set ) {
   --changed;
   return( false );
   }
  if( ! can_retry )
   return( false );
  ++changed;
  return( true );
  }
 };

/*--------------------------------------------------------------------------*/

int main( void )
{
 auto father = new OwnBlock;
 auto & x = * new std::vector< ColVariable >( 1 );
 x[ 0 ].set_type( ColVariable::kNonNegative , eNoMod );
 father->add_static_variable( x , "x" );
 owned( father->get_static_variable_groups() , & x );
 auto obj = new FRealObjective( father , new LinearFunction(
			{ std::make_pair( & x[ 0 ] , 1.0 ) } ) );
 obj->set_sense( Objective::eMin , eNoMod );
 father->set_objective( obj , eNoMod );

 const double NaN = std::numeric_limits< double >::quiet_NaN();
 int failures = 0;
 auto check = [ & ]( const std::string & what , double gap1 , int second ,
		     double gap2 , bool can_retry , double abs , int status ,
		     int solves ) {
  auto s = new LowPrecisionSolver;
  s->gap1 = gap1;
  s->second = second;
  s->gap2 = gap2;
  s->can_retry = can_retry;
  s->abs = abs;
  father->register_Solver( s );
  const int st = s->compute();
  const bool ok = ( st == status ) && ( s->solves == solves ) &&
                  ( s->changed == 0 ) &&
                  ( s->get_num_low_precision_retries() == solves - 1 );
  std::cout << what << ": status " << st << ", " << s->solves
	    << " solves" << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;
  father->unregister_Solver( s , true );
  };

 const double inf = std::numeric_limits< double >::infinity();
 const int kOK = Solver::kOK;
 const int kLP = Solver::kLowPrecision;
 check( "gap within" , 5e-5 , kOK , 0 , true , inf , kOK , 1 );
 check( "solved again optimal" , 1 , kOK , 0 , true , inf , kOK , 2 );
 check( "solved again within" , 1 , kLP , 5e-5 , true , inf , kOK , 2 );
 check( "solved again beyond" , 1 , kLP , 1 , true , inf , kLP , 2 );
 check( "nothing to retry" , 1 , kOK , 0 , false , inf , kLP , 1 );
 check( "no gap" , NaN , kLP , NaN , true , inf , kLP , 2 );
 check( "within dblAbsAcc" , 1 , kOK , 0 , true , 2 , kOK , 1 );

 delete father;

 std::cout << ( failures ? "Shit happened!!" : "All tests passed!!" )
	   << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_low_precision.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
