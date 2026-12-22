/*--------------------------------------------------------------------------*/
/*-------------------------- File test_cpx_api.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the lists of CPXMILPSolverAPI.h, which CPXMILPSolver built with
 * MILPSolver_CPLEX_RUNTIME uses in place of the header of CPLEX, against
 * the header of CPLEX installed where it is built: the type of each
 * function and the value of each constant. The checks are made by the
 * compiler, so that the test fails to build if any differs; the program
 * does nothing.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <type_traits>

#include <ilcplex/cplex.h>

#define CPX_API_LISTS_ONLY
#include "CPXMILPSolverAPI.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- CHECKS ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a value equal to the one of the header of CPLEX
template< class T >
constexpr bool same( T a , T b ) { return( a == b ); }

#define CPX_API_CHECK_FUNCTION( type , name , args ) \
 static_assert( std::is_same_v< decltype( & ::name ) , type ( * ) args > , \
		"the type of " #name " differs from the header of CPLEX" );
 CPX_API_FUNCTIONS( CPX_API_CHECK_FUNCTION )
#undef CPX_API_CHECK_FUNCTION

#define CPX_API_CHECK_CONSTANT( type , name , value ) \
 static_assert( same( static_cast< type >( name ) , \
		      static_cast< type >( value ) ) , \
		"the value of " #name " differs from the header of CPLEX" );
 CPX_API_CONSTANTS( CPX_API_CHECK_CONSTANT )
#undef CPX_API_CHECK_CONSTANT

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void ) { return( 0 ); }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_cpx_api.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
