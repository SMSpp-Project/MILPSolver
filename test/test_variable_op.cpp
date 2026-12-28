/*--------------------------------------------------------------------------*/
/*------------------------ File test_variable_op.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Main for testing the deletion of whole columns by the :MILPSolver
 *
 * A :MILPSolver that deletes the columns of a VariableGroupMod of deleted
 * Variable whole says so by Modification::eVariableOp in concerned_by(), and a
 * Block listened to only by such Solver deletes its Variable without the
 * removal of their coefficients row by row [see
 * Block::variable_ops_taken_whole()]. The tester checks that the :MILPSolver
 * declaring the bit are those that delete the columns at once, and that the
 * model they keep is right: the dual representation of a
 * PolyhedralFunctionBlock, i.e., the choice of a convex combination of the
 * rows of a polyhedral function, gets rows, i.e., columns, added and then
 * deleted (a range, then a subset), and after each deletion the value found
 * by the :MILPSolver attached all along is that found by one of the same
 * kind attached afterwards, which reads the model from scratch. This is done
 * with the :MILPSolver alone, when the row-by-row Modification are left out,
 * and together with a FakeSolver, which does not declare the bit and makes
 * them be issued as before.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "PolyhedralFunctionBlock.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Range = Block::Range;
using Subset = Block::Subset;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the :MILPSolver that delete the columns at once
static const std::vector< std::string > ColumnSolvers =
 { "CPXMILPSolver" , "GRBMILPSolver" , "HiGHSMILPSolver" , "MOSEKMILPSolver" };

/// the :MILPSolver that do not, each skipped if it is not in the factory
static const std::vector< std::string > OtherSolvers =
 { "SCIPMILPSolver" , "DAQPMILPSolver" , "QPOASESMILPSolver" ,
   "ClarabelMILPSolver" , "ProxQPMILPSolver" , "PIQPMILPSolver" ,
   "OSQPMILPSolver" , "HPIPMMILPSolver" , "PDHCGMILPSolver" };

/// the tolerance of every comparison
static constexpr double Eps = 1e-7;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// true if the :MILPSolver of the given name declares eVariableOp
static bool declares( const std::string & name )
{
 auto solver = Solver::new_Solver( name );
 const bool whole = solver->concerned_by() & Modification::eVariableOp;
 delete solver;
 return( whole );
 }

/*--------------------------------------------------------------------------*/
/// the value a new :MILPSolver of the given name finds on the Block

static double from_scratch( Block * block , const std::string & name )
{
 auto solver = static_cast< CDASolver * >( Solver::new_Solver( name ) );
 block->register_Solver( solver );
 const auto status = solver->compute( false );
 const double value = status == Solver::kOK ? solver->get_var_value()
                                            : NAN;
 block->unregister_Solver( solver , true );
 return( value );
 }

/*--------------------------------------------------------------------------*/
/// adds and deletes rows under the given :MILPSolver, with or without a
/// FakeSolver, and compares its values with those found from scratch

static bool delete_columns( const std::string & name , bool fake )
{
 // the father, with the variables of the function; these and its Objective
 // are declared first, so that they outlive it
 std::vector< ColVariable > x( 2 );
 std::unique_ptr< FRealObjective > obj;
 AbstractBlock father;
 father.add_static_variable( x , "x" );
 auto pfb = new PolyhedralFunctionBlock( & father );
 father.add_nested_Block( pfb );
 pfb->get_PolyhedralFunction().set_variables( { & x[ 0 ] , & x[ 1 ] } );
 pfb->get_PolyhedralFunction().set_PolyhedralFunction(
				       { { 1 , 2 } , { 3 , 1 } } , { 0 , 1 } );

 // the dual representation, bits 0 and 1, without scaling
 SimpleConfiguration< int > cfg( 1 + 2 );
 pfb->generate_abstract_variables( & cfg );
 pfb->generate_abstract_constraints();
 pfb->generate_objective();

 // the father has an empty Objective of the same sense
 obj.reset( new FRealObjective( & father , new LinearFunction() ) );
 obj->set_sense( pfb->get_objective()->get_sense() , eNoMod );
 father.set_objective( obj.get() , eNoMod );

 auto solver = static_cast< CDASolver * >( Solver::new_Solver( name ) );
 father.register_Solver( solver );
 Solver * tap = nullptr;
 if( fake ) {
  tap = Solver::new_Solver( "FakeSolver" );
  father.register_Solver( tap );
  }

 bool ok = pfb->variable_ops_taken_whole() == ( ! fake );
 if( ! ok )
  std::cout << "wrong variable_ops_taken_whole() ";

 // three more rows, then a range of them deleted, then a subset
 auto & pf = pfb->get_PolyhedralFunction();
 pf.add_row( { 2 , 1 } , 2 );
 pf.add_row( { 1 , 3 } , -1 );
 pf.add_row( { 4 , 1 } , 3 );
 solver->compute( false );

 for( int step = 0 ; step < 2 ; ++step ) {
  if( step == 0 )
   pf.delete_rows( Range( 1 , 3 ) );
  else
   pf.delete_rows( Subset( { 0 , 2 } ) , true );

  if( solver->compute( false ) != Solver::kOK ) {
   std::cout << "status not kOK after deletion " << step << " ";
   ok = false;
   continue;
   }
  const double value = solver->get_var_value();
  const double fresh = from_scratch( & father , name );
  if( ! ( std::abs( value - fresh ) <= Eps ) ) {
   std::cout << "value " << value << " != " << fresh << " after deletion "
	     << step << " ";
   ok = false;
   }
  }

 father.unregister_Solver( solver , true );
 if( tap )
  father.unregister_Solver( tap , true );

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 bool all_passed = true;

 for( const auto & name : OtherSolvers )
  if( Solver::has_Solver( name ) && declares( name ) ) {
   std::cout << name << " declares eVariableOp -> Error" << std::endl;
   all_passed = false;
   }

 for( const auto & name : ColumnSolvers ) {
  if( ! Solver::has_Solver( name ) )
   continue;
  if( ! declares( name ) ) {
   std::cout << name << " does not declare eVariableOp -> Error" << std::endl;
   all_passed = false;
   continue;
   }
  for( bool fake : { false , true } ) {
   std::cout << name << ( fake ? ", with a FakeSolver: " : ", alone: " );
   const bool ok = delete_columns( name , fake );
   std::cout << ( ok ? "-> OK" : "-> Error" ) << std::endl;
   all_passed = all_passed && ok;
   }
  }

 if( all_passed )
  std::cout << "All tests passed!!" << std::endl;
 else
  std::cout << "Shit happened!!" << std::endl;

 return( all_passed ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_variable_op.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
