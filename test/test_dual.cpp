/*--------------------------------------------------------------------------*/
/*--------------------------- File test_dual.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * This file contains the implementation of a series of tests to verify the
 * dual solution returned by *MILPSolver. These tests are intended to ensure
 * that the convention established by RowConstraint regarding dual solutions
 * is respected by the Solver.
 *
 * \author Enrico Calandrini \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 * 
 * \author Rafael Durbano Lobato \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Rafael Durbano Lobato
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iostream>
#include <list>
#include <string>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "test_common.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "CDASolver.h"

#include "OneVarConstraint.h"
#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

// namespace for the tests of the Structured Modeling System++ (SMS++)
using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

/// reads the BlockSolverConfig, naming a :MILPSolver this build does have
/** The file names one :MILPSolver, which is not necessarily one the build
 * has; each name it does not have is replaced by the first of these that the
 * factory does hold, so that the same file works wherever it is run. */

BlockSolverConfig * get_lpbsc( void )
{
 static const std::vector< std::string > SolverNames =
  { "CPXMILPSolver" , "GRBMILPSolver" , "MOSEKMILPSolver" , "HiGHSMILPSolver" ,
    "SCIPMILPSolver" };

 auto lpbsc = dynamic_cast< BlockSolverConfig * >(
		     Configuration::deserialize( "LPPar-dual.txt" ) );
 keep_available_Solvers( lpbsc , "LPPar-dual.txt" , 1 );

 for( Block::Index i = 0 ; i < lpbsc->num_ComputeConfig() ; ++i ) {
  if( Solver::has_Solver( lpbsc->get_SolverName( i ) ) )
   continue;
  std::string found;
  for( const auto & name : SolverNames )
   if( Solver::has_Solver( name ) ) {
    found = name;
    break;
    }
  if( found.empty() ) {
   std::cerr << "Error: no :MILPSolver in this build" << std::endl;
   exit( 1 );
   }
  std::cout << lpbsc->get_SolverName( i ) << " is not in the factory, "
            << found << " takes its place" << std::endl;
  lpbsc->set_Solver_name( i , std::move( found ) );
  }

 return( lpbsc );
 }

/*--------------------------------------------------------------------------*/

double get_obj_sign( Objective::of_type sense ) {
 switch( sense ) {
  case( Objective::eMin ): return( -1 );
  case( Objective::eMax ): return( 1 );
  default: return( 0 );
 }
}

/*--------------------------------------------------------------------------*/

void test_lower( Objective::of_type sense , const bool frow_constraint ) {

 /* min/max [+/-] x
  * s.t. x >= 1
  */

 auto lp = new OwnBlock;

 // Variable

 auto x = new ColVariable;
 lp->add_static_variable( *x , "x" );
 owned( lp->get_static_variable_groups() , x );

 // Objective

 const auto obj_sign = get_obj_sign( sense );

 auto objective_function = new LinearFunction();
 objective_function->add_variable( x , - obj_sign );

 auto objective = new FRealObjective( lp , objective_function );
 objective->set_sense( sense );

 lp->set_objective( objective );

 // Constraint

 RowConstraint * constraint{};

 if( frow_constraint ) {
  auto constraint_ = new FRowConstraint;
  auto function = new LinearFunction();
  function->add_variable( x , 1.0 );
  constraint_->set_function( function );
  constraint_->set_lhs( 1.0 );
  constraint_->set_rhs( Inf< double >() );
  lp->add_static_constraint( *constraint_ , "constraint" );
  owned( lp->get_static_constraint_groups() , constraint_ );
  constraint = constraint_;
 }
 else {
  auto constraint_ = new LBConstraint;
  constraint_->set_variable( x );
  constraint_->set_lhs( 1.0 );
  constraint_->set_rhs( Inf< double >() );
  lp->add_static_constraint( *constraint_ , "constraint" );
  owned( lp->get_static_constraint_groups() , constraint_ );
  constraint = constraint_;
 }

 // Solver

 auto lpbsc = get_lpbsc();

 lpbsc->apply( lp );
 lpbsc->clear();  // keep the clear()-ed BlockSolverConfig for final cleanup

 // Solve and check solution

 Solver * solver = ( lp->get_registered_solvers() ).front();

 auto CDASp = dynamic_cast< CDASolver * >( solver );
 
 auto status = CDASp->compute();

 assert( status == Solver::kOK );

 assert( CDASp->has_var_solution() );
 solver->get_var_solution();

 assert( CDASp->has_dual_solution() );
 CDASp->get_dual_solution();

 const auto dual = constraint->get_dual();

 assert( obj_sign * dual == 1 );
 
 lpbsc->apply( lp );

 delete lpbsc;
 delete lp;
}

/*--------------------------------------------------------------------------*/

void test_upper( Objective::of_type sense , const bool frow_constraint ) {

 /* min/max [-/+] x
  * s.t. x <= 1
  */

 auto lp = new OwnBlock;

 // Variable

 auto x = new ColVariable;
 lp->add_static_variable( *x , "x" );
 owned( lp->get_static_variable_groups() , x );

 // Objective

 const auto obj_sign = get_obj_sign( sense );

 auto objective_function = new LinearFunction();
 objective_function->add_variable( x , obj_sign );

 auto objective = new FRealObjective( lp , objective_function );
 objective->set_sense( sense );

 lp->set_objective( objective );

 // Constraint

 RowConstraint * constraint{};

 if( frow_constraint ) {
  auto constraint_ = new FRowConstraint;
  auto function = new LinearFunction();
  function->add_variable( x , 1.0 );
  constraint_->set_function( function );
  constraint_->set_lhs( -Inf< double >() );
  constraint_->set_rhs( 1.0 );
  lp->add_static_constraint( *constraint_ , "constraint" );
  owned( lp->get_static_constraint_groups() , constraint_ );
  constraint = constraint_;
 }
 else {
  auto constraint_ = new UBConstraint;
  constraint_->set_variable( x );
  constraint_->set_lhs( -Inf< double >() );
  constraint_->set_rhs( 1.0 );
  lp->add_static_constraint( *constraint_ , "constraint" );
  owned( lp->get_static_constraint_groups() , constraint_ );
  constraint = constraint_;
 }

 // Solver

 auto lpbsc = get_lpbsc();

 lpbsc->apply( lp );
 lpbsc->clear();  // keep the clear()-ed BlockSolverConfig for final cleanup

 // Solve and check solution

 Solver * solver = ( lp->get_registered_solvers() ).front();
 
 auto CDASp = dynamic_cast< CDASolver * >( solver );
 
 auto status = CDASp->compute();

 assert( CDASp->has_var_solution() );
 CDASp->get_var_solution();

 assert( CDASp->has_dual_solution() );
 CDASp->get_dual_solution();

 const auto dual = constraint->get_dual();

 assert( obj_sign * dual == - 1 );

 lpbsc->apply( lp );

 delete lpbsc;
 delete lp;
}

/*--------------------------------------------------------------------------*/

void test_equality( Objective::of_type sense , const bool frow_constraint ) {

 /* min/max x
  * s.t. x = 1
  */

 auto lp = new OwnBlock;

 // Variable

 auto x = new ColVariable;
 lp->add_static_variable( *x , "x" );
 owned( lp->get_static_variable_groups() , x );

 // Objective

 auto objective_function = new LinearFunction();
 objective_function->add_variable( x , 1.0 );

 auto objective = new FRealObjective( lp , objective_function );
 objective->set_sense( sense );

 lp->set_objective( objective );

 // Constraint

 RowConstraint * constraint{};

 if( frow_constraint ) {
  auto constraint_ = new FRowConstraint;
  auto function = new LinearFunction();
  function->add_variable( x , 1.0 );
  constraint_->set_function( function );
  constraint_->set_both( 1.0 );
  lp->add_static_constraint( *constraint_ , "constraint" );
  owned( lp->get_static_constraint_groups() , constraint_ );
  constraint = constraint_;
 }
 else {
  auto constraint_ = new BoxConstraint;
  constraint_->set_variable( x );
  constraint_->set_both( 1.0 );
  lp->add_static_constraint( *constraint_ , "constraint" );
  owned( lp->get_static_constraint_groups() , constraint_ );
  constraint = constraint_;
 }

 // Solver

 auto lpbsc = get_lpbsc();

 lpbsc->apply( lp );
 lpbsc->clear();  // keep the clear()-ed BlockSolverConfig for final cleanup

 // Solve and check solution

 Solver * solver = ( lp->get_registered_solvers() ).front();
 
 auto CDASp = dynamic_cast< CDASolver * >( solver );
 
 auto status = CDASp->compute();

 assert( CDASp->has_var_solution() );
 CDASp->get_var_solution();

 assert( CDASp->has_dual_solution() );
 CDASp->get_dual_solution();

 const auto dual = constraint->get_dual();

 assert( dual == -1 );

 lpbsc->apply( lp );

 delete lpbsc;
 delete lp;
}

/*--------------------------------------------------------------------------*/

int test_dynamic_in_wrapper( void ) {
 /* The coupling row of a Benders subproblem is a dynamic Constraint of a
  * Block whose sub-Blocks carry the model:
  *
  *    wrapper                     y[ 1 ] <= 1   (dynamic)
  *     +-- inner
  *          +-- sub 0    min - y[ 0 ] , y[ 0 ] <= 2 , 0 <= y[ 0 ] <= 10
  *          +-- sub 1    min - 2 y[ 1 ] , y[ 1 ] <= 3 , 0 <= y[ 1 ] <= 10
  *
  * whose optimum is - 2 - 2 = - 4 and whose derivative in the right-hand
  * side of the dynamic row is - 2, that row being the one that binds
  * y[ 1 ]. The dynamic rows reach the Solver after all the static ones,
  * whatever Block they belong to, so a dual written by walking the groups
  * of each Block in turn lands on the wrong row. The checks are explicit
  * rather than assert()-ed, an optimized build having no assert(). */

 int failures = 0;

 for( const std::string name :
       { "CPXMILPSolver" , "GRBMILPSolver" , "MOSEKMILPSolver" ,
         "HiGHSMILPSolver" , "DAQPMILPSolver" , "QPOASESMILPSolver" ,
         "ClarabelMILPSolver" , "ProxQPMILPSolver" , "PIQPMILPSolver" ,
         "OSQPMILPSolver" , "HPIPMMILPSolver" , "PDHCGMILPSolver" } ) {
  if( ! Solver::has_Solver( name ) ) {
   std::cout << name << ": not in the factory, skipped" << std::endl;
   continue;
   }
  auto solver = Solver::new_Solver( name );
  solver->set_par( Solver::intLogVerb , 0 );

  auto wrapper = new OwnBlock;
  auto inner = new OwnBlock( wrapper );
  wrapper->add_nested_Block( inner );

  ColVariable * y[ 2 ];
  FRowConstraint * cap[ 2 ];

  for( int k = 0 ; k < 2 ; ++k ) {
   auto sub = new OwnBlock( inner );

   y[ k ] = new ColVariable;
   y[ k ]->set_type( ColVariable::kContinuous );
   sub->add_static_variable( * y[ k ] , "y" );
   owned( sub->get_static_variable_groups() , y[ k ] );

   auto box = new BoxConstraint;
   box->set_variable( y[ k ] );
   box->set_lhs( 0 );
   box->set_rhs( 10 );
   sub->add_static_constraint( * box , "box" );
   owned( sub->get_static_constraint_groups() , box );

   cap[ k ] = new FRowConstraint;
   auto cf = new LinearFunction();
   cf->add_variable( y[ k ] , 1.0 );
   cap[ k ]->set_function( cf );
   cap[ k ]->set_lhs( - Inf< double >() );
   cap[ k ]->set_rhs( 2.0 + k );
   sub->add_static_constraint( * cap[ k ] , "cap" );
   owned( sub->get_static_constraint_groups() , cap[ k ] );

   auto of = new LinearFunction();
   of->add_variable( y[ k ] , - 1.0 - k );
   auto objective = new FRealObjective( sub , of );
   objective->set_sense( Objective::eMin );
   sub->set_objective( objective );

   inner->add_nested_Block( sub );
   }

  auto wobj = new FRealObjective( wrapper , new LinearFunction() );
  wobj->set_sense( Objective::eMin );
  wrapper->set_objective( wobj );

  auto link = new std::list< FRowConstraint >( 1 );
  auto lf = new LinearFunction();
  lf->add_variable( y[ 1 ] , 1.0 );
  link->front().set_function( lf );
  link->front().set_lhs( - Inf< double >() );
  link->front().set_rhs( 1.0 );
  wrapper->add_dynamic_constraint( * link , "link" );
  owned( wrapper->get_dynamic_constraint_groups() , link );

  wrapper->register_Solver( solver );

  const auto status = solver->compute();
  auto CDASp = dynamic_cast< CDASolver * >( solver );

  bool ok = ( status == Solver::kOK ) && CDASp && CDASp->has_dual_solution();
  if( ok ) {
   solver->get_var_solution();
   CDASp->get_dual_solution();

   // PDHCG, a first-order method, stops at relative residuals and gap of
   // 1e-8, which leave errors of a few 1e-8 here
   const double tol = ( name == "PDHCGMILPSolver" ) ? 1e-6 : 1e-9;
   ok = ( std::abs( solver->get_var_value() + 4.0 ) <= tol ) &&
        ( std::abs( link->front().get_dual() - 2.0 ) <= tol ) &&
        ( std::abs( cap[ 0 ]->get_dual() - 1.0 ) <= tol ) &&
        ( std::abs( cap[ 1 ]->get_dual() ) <= tol );
   }

  std::cout << name << ": value = " << solver->get_var_value()
            << ", dual of the dynamic row = " << link->front().get_dual()
            << " (2 expected), of the static ones = "
            << cap[ 0 ]->get_dual() << " (1) and " << cap[ 1 ]->get_dual()
            << " (0)" << ( ok ? " -> OK" : " -> KO" ) << std::endl;

  if( ! ok )
   ++failures;

  wrapper->unregister_Solver( solver );
  delete solver;
  delete wrapper;
  }

 return( failures );
 }

/*--------------------------------------------------------------------------*/

int test_no_duals( void ) {
 /* min - x , x <= 2.5 , 0 <= x <= 3 , x integer: each :MILPSolver of
  * LPPar-nodual.txt that the build has solves it with no dual solution to
  * give, SCIPMILPSolver because intComputeDuals is 0 (on the continuous
  * relaxation, with the check of the optimality conditions on, which then
  * measures the primal residual only) and HiGHSMILPSolver because it
  * solves a MIP. compute() has to return kOK and get_dual_solution() has to
  * throw, rather than writing in the Block duals that mean nothing. With
  * 2.6 <= x <= 2.9 the problem is infeasible, and HiGHSMILPSolver, which
  * then has no solution, has to throw in get_var_solution() as well. */

 int failures = 0;

 auto bsc = dynamic_cast< BlockSolverConfig * >(
		     Configuration::deserialize( "LPPar-nodual.txt" ) );
 if( ! bsc ) {
  std::cerr << "Error: LPPar-nodual.txt is not a BlockSolverConfig"
	    << std::endl;
  return( 1 );
  }
 for( Block::Index i = bsc->num_ComputeConfig() ; i-- ; )
  if( ! Solver::has_Solver( bsc->get_SolverName( i ) ) )
   bsc->remove_ComputeConfig( i );

 for( bool infeasible : { false , true } )
 for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i ) {
  const auto name = bsc->get_SolverName( i );
  if( infeasible && ( name != "HiGHSMILPSolver" ) )
   continue;
   auto mip = new OwnBlock;

  auto x = new ColVariable;
  x->set_type( ColVariable::kInteger );
  mip->add_static_variable( *x , "x" );
   owned( mip->get_static_variable_groups() , x );

  auto box = new BoxConstraint;
  box->set_variable( x );
  box->set_lhs( infeasible ? 2.6 : 0 );
  box->set_rhs( infeasible ? 2.9 : 3 );
  mip->add_static_constraint( *box , "box" );
   owned( mip->get_static_constraint_groups() , box );

  auto row = new FRowConstraint;
  auto rf = new LinearFunction();
  rf->add_variable( x , 1.0 );
  row->set_function( rf );
  row->set_lhs( - Inf< double >() );
  row->set_rhs( 2.5 );
  mip->add_static_constraint( *row , "row" );
   owned( mip->get_static_constraint_groups() , row );

  auto of = new LinearFunction();
  of->add_variable( x , - 1.0 );
  auto objective = new FRealObjective( mip , of );
  objective->set_sense( Objective::eMin );
  mip->set_objective( objective );

  // the i-th Solver alone
  auto one = dynamic_cast< BlockSolverConfig * >( bsc->clone() );
  for( Block::Index k = one->num_ComputeConfig() ; k-- ; )
   if( k != i )
    one->remove_ComputeConfig( k );
  one->apply( mip );
  one->clear();

  auto solver = mip->get_registered_solvers().front();
  const auto status = solver->compute();

  bool thrown = false;
  try {
   if( infeasible )
    solver->get_var_solution();
   else
    static_cast< CDASolver * >( solver )->get_dual_solution();
   }
  catch( std::exception & ) {
   thrown = true;
   }

  const bool ok = ( status == ( infeasible ? Solver::kInfeasible
                                           : Solver::kOK ) ) && thrown;
  const std::string what = infeasible ? "get_var_solution()"
                                      : "get_dual_solution()";
  std::cout << name << ": status " << status << ", " << what
            << ( thrown ? " throws" : " writes a solution" )
            << ( ok ? " -> OK" : " -> KO" ) << std::endl;
  if( ! ok )
   ++failures;

  one->apply( mip );
  delete one;
  delete mip;
  }

 delete bsc;
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int run() {

 // Test dual solution

 for( auto frow_constraint : { true , false } ) {
  for( auto sense : { Objective::eMin , Objective::eMax } ) {
   test_lower( sense , frow_constraint );
   test_upper( sense , frow_constraint );
   test_equality( sense , frow_constraint );
  }
 }

 // the dual of a dynamic row of a Block whose sub-Blocks carry the model,
 // and no dual where the Solver has none
 return( test_dynamic_in_wrapper() + test_no_duals() );
}

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 return( run() );
}

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_dual.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
