/*--------------------------------------------------------------------------*/
/*-------------------------- File test_grb_api.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the lists of GRBMILPSolverAPI.h, which GRBMILPSolver built with
 * MILPSolver_GUROBI_RUNTIME uses in place of the header of Gurobi, against
 * the header of Gurobi installed where it is built: the type of each
 * function and the value of each constant (the names of the attributes and
 * of the parameters, which Gurobi reads whatever their case, up to the
 * case). The checks are made by the compiler, so that the test fails to
 * build if any differs; the program does nothing.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <type_traits>

#include <gurobi_c.h>

#define GRB_API_LISTS_ONLY
#include "GRBMILPSolverAPI.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- CHECKS ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a value equal to the one of the header of Gurobi; two names equal up to
/// the case
template< class T >
constexpr bool same( T a , T b ) { return( a == b ); }

constexpr bool same( const char * a , const char * b ) {
 auto low = []( char c ) {
  return( ( c >= 'A' ) && ( c <= 'Z' ) ? char( c - 'A' + 'a' ) : c ); };
 for( ; *a && *b ; ++a , ++b )
  if( low( *a ) != low( *b ) )
   return( false );
 return( *a == *b );
 }

#define GRB_API_CHECK_FUNCTION( type , name , args ) \
 static_assert( std::is_same_v< decltype( & ::name ) , type ( * ) args > , \
		"the type of " #name " differs from the header of Gurobi" );
 GRB_API_FUNCTIONS( GRB_API_CHECK_FUNCTION )
#undef GRB_API_CHECK_FUNCTION

#define GRB_API_CHECK_CONSTANT( type , name , value ) \
 static_assert( same( static_cast< type >( name ) , \
		      static_cast< type >( value ) ) , \
		"the value of " #name " differs from the header of Gurobi" );
 GRB_API_CONSTANTS( GRB_API_CHECK_CONSTANT )
#undef GRB_API_CHECK_CONSTANT

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void ) { return( 0 ); }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_grb_api.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
