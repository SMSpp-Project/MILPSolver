/*--------------------------------------------------------------------------*/
/*----------------------- File test_quad_modify.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a change of an off-diagonal coefficient of a QuadFunction in
 * the Objective reaches a :MILPSolver right: the problem
 *
 *     min  x_1^2 + x_2^2 + x_3^2 + a x_1 x_2 + b x_2 x_3 - x_1 - 2 x_2 - 3 x_3
 *     s.t. -10 <= x_i <= 10
 *
 * is loaded with ( a0 , b0 ), a and b are changed by
 * QuadFunction::modify_term() and the problem is solved again, and the value
 * is compared with that of a fresh Solver of the same type loaded with the
 * new coefficients. Then x_2 is removed from the QuadFunction, which takes
 * away its off-diagonal terms as well, and given back as x_2^2 alone (so
 * that the Hessian stays positive definite, as some back-ends need): what
 * is left is x_1^2 - x_1 + x_2^2 + x_3^2 - 3 x_3, whose minimum is -2.5,
 * which the Solver finds only if the old off-diagonal terms are gone.
 * Last, the linear coefficients of x_1 and x_2 and both the coefficients
 * of x_3 are changed (a C05FunctionModLinRngd, a C05FunctionModLinSbst and
 * a DQuadFunctionModRngd), which gives
 *
 *     x_1^2 + 2 x_1 + x_2^2 - 2 x_2 + 2 x_3^2 - 4 x_3
 *
 * whose minimum is -4. Each :MILPSolver among CPXMILPSolver, GRBMILPSolver,
 * MOSEKMILPSolver, SCIPMILPSolver, HiGHSMILPSolver, DAQPMILPSolver,
 * QPOASESMILPSolver, ClarabelMILPSolver, ProxQPMILPSolver, PIQPMILPSolver,
 * OSQPMILPSolver, QPMADMILPSolver, QuadProgMILPSolver, HPIPMMILPSolver,
 * PERMONMILPSolver and PDHCGMILPSolver that is not in the factory is
 * skipped.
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
#include <stdexcept>

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "OneVarConstraint.h"

#include "QuadFunction.h"

#include "Solver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

struct Problem {
 AbstractBlock * block;
 QuadFunction * f;
 };

static Problem make_problem( double a , double b )
{
 auto block = new OwnBlock;

 std::vector< ColVariable > & x = * new std::vector< ColVariable >( 3 );
 block->add_static_variable( x , "x" );
 owned( block->get_static_variable_groups() , & x );

 auto & box = * new std::vector< BoxConstraint >( 3 );
 for( int i = 0 ; i < 3 ; ++i ) {
  box[ i ].set_variable( & x[ i ] );
  box[ i ].set_lhs( -10 );
  box[ i ].set_rhs( 10 );
  }
 block->add_static_constraint( box , "box" );
 owned( block->get_static_constraint_groups() , & box );

 QuadFunction::v_coeff_triple diag;
 for( int i = 0 ; i < 3 ; ++i )
  diag.emplace_back( & x[ i ] , - double( i + 1 ) , 1.0 );

 QuadFunction::v_off_diag_term offdiag = { { 1 , 0 , a } , { 2 , 1 , b } };

 auto f = new QuadFunction( std::move( diag ) , std::move( offdiag ) );
 auto obj = new FRealObjective( block , f );
 obj->set_sense( Objective::eMin , eNoMod );
 block->set_objective( obj , eNoMod );

 return( Problem{ block , f } );
 }

/*--------------------------------------------------------------------------*/

static bool solve( Solver * s , double & value )
{
 int status;
 try {
  status = s->compute();
  }
 catch( const std::exception & e ) {
  std::cout << "compute() threw: " << e.what() << std::endl;
  return( false );
  }
 if( ( status < Solver::kOK ) || ( status >= Solver::kError ) )
  return( false );
 value = s->get_var_value();
 return( true );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const double a0 = 0.3 , b0 = -0.2 , a1 = -0.7 , b1 = 0.6;
 int failures = 0;

 for( const std::string name :
      { "CPXMILPSolver" , "GRBMILPSolver" , "MOSEKMILPSolver" ,
	"SCIPMILPSolver" ,
	"HiGHSMILPSolver" , "DAQPMILPSolver" , "QPOASESMILPSolver" ,
	"ClarabelMILPSolver" , "ProxQPMILPSolver" , "PIQPMILPSolver" ,
	"OSQPMILPSolver" , "QPMADMILPSolver" , "QuadProgMILPSolver" ,
	"HPIPMMILPSolver" , "PERMONMILPSolver" , "PDHCGMILPSolver" } ) {
  if( ! Solver::has_Solver( name ) ) {
   std::cout << name << ": not in the factory, skipped" << std::endl;
   continue;
   }
  auto s = Solver::new_Solver( name );

  s->set_par( Solver::intLogVerb , 0 );

  auto p = make_problem( a0 , b0 );
  p.block->register_Solver( s );

  double before , after , fresh;
  if( ! solve( s , before ) ) {
   std::cout << name << ": the first solve failed" << std::endl;
   ++failures;
   p.block->unregister_Solver( s );
   delete s;
   delete p.block;
   continue;
   }

  p.f->modify_term( 1 , 0 , a1 );
  p.f->modify_term( 2 , 1 , b1 );
  const bool ok_after = solve( s , after );

  auto q = make_problem( a1 , b1 );
  auto s2 = Solver::new_Solver( name );
  s2->set_par( Solver::intLogVerb , 0 );
  q.block->register_Solver( s2 );
  const bool ok_fresh = solve( s2 , fresh );

  const bool ok = ok_after && ok_fresh &&
   ( std::abs( after - fresh ) <= 1e-6 * std::max( 1.0 , std::abs( fresh ) ) );

  std::cout << name << ": before = " << before << ", after the change = "
            << after << ", loaded anew = " << fresh
            << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;

  // x_2 goes, and with it a1 x_1 x_2 and b1 x_2 x_3, and comes back alone
  auto x2 = static_cast< ColVariable * >( p.f->get_active_var( 1 ) );
  p.f->remove_variable( 1 );
  p.f->add_variables( { { x2 , 0.0 , 1.0 } } , {} );
  double removed = NAN;
  const bool ok_removed = solve( s , removed ) &&
                          ( std::abs( removed + 2.5 ) <= 1e-6 * 2.5 );
  std::cout << name << ": after the removal of x_2 = " << removed
            << " (-2.5)" << ( ok_removed ? " -> OK" : " -> KO" )
            << std::endl;
  if( ! ok_removed )
   ++failures;

  // the linear coefficient of x_1 goes to 2 (a C05FunctionModLinRngd),
  // that of x_2 to -2 (a C05FunctionModLinSbst), and x_3 has 2 x_3^2 -
  // 4 x_3 (a DQuadFunctionModRngd): x_1^2 + 2 x_1 + x_2^2 - 2 x_2 +
  // 2 x_3^2 - 4 x_3, whose minimum is -4
  auto x1 = static_cast< ColVariable * >( p.f->get_active_var( 0 ) );
  auto x3 = static_cast< ColVariable * >( p.f->get_active_var( 1 ) );
  p.f->modify_linear_coefficient( p.f->is_active( x1 ) , 2.0 );
  p.f->modify_linear_coefficients( { -2.0 } , { p.f->is_active( x2 ) } );
  p.f->DQuadFunction::modify_term( p.f->is_active( x3 ) , -4.0 , 2.0 );
  double changed = NAN;
  const bool ok_changed = solve( s , changed ) &&
                          ( std::abs( changed + 4 ) <= 1e-6 * 4 );
  std::cout << name << ": after the change of the diagonal = " << changed
            << " (-4)" << ( ok_changed ? " -> OK" : " -> KO" )
            << std::endl;
  if( ! ok_changed )
   ++failures;

  p.block->unregister_Solver( s );
  q.block->unregister_Solver( s2 );
  delete s;
  delete s2;
  delete p.block;
  delete q.block;
  }

 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_quad_modify.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
