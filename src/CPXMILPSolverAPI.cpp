/*--------------------------------------------------------------------------*/
/*------------------------ File CPXMILPSolverAPI.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The functions of the Callable Library of CPLEX that CPXMILPSolver uses,
 * as pointers to those of the library of CPLEX, which load() opens [see
 * CPXMILPSolverAPI.h]. Built only with MILPSolver_CPLEX_RUNTIME.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <initializer_list>
#include <iostream>
#include <mutex>
#include <utility>
#include <vector>

#include <SMSFactory.h>

#include "CPXMILPSolverAPI.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

namespace fs = std::filesystem;

namespace SMSpp_di_unipi_it::CPXMILPSolverAPI {

/*--------------------------------------------------------------------------*/
/*------------------------------ THE POINTERS ------------------------------*/
/*--------------------------------------------------------------------------*/

#define CPX_API_POINTER( type , name , args ) type ( * name ) args = nullptr;
 CPX_API_FUNCTIONS( CPX_API_POINTER )
#undef CPX_API_POINTER

/*--------------------------------------------------------------------------*/
/*--------------------------------- LOCALS ---------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the versions of CPLEX that CPXMILPSolver supports, the most recent
/// first, which is the order in which their libraries are tried: the name
/// of the library, as the version is written in it, and the version as
/// CPXversionnumber() gives it
constexpr std::pair< const char * , int > CPXVersions[] = {
 { "2220" , 22020000 } , { "2212" , 22010200 } , { "2211" , 22010100 } ,
 { "2210" , 22010000 } , { "2010" , 20010000 } , { "12100" , 12100000 } };

/// the directories of the libraries of CPLEX, in an installation of it
constexpr const char * CPXPlatforms[] = {
 "x86-64_linux" , "arm64_linux" , "ppc64le_linux" , "s390x_linux" ,
 "x86-64_osx" , "arm64_osx" , "x64_win64" };

/*--------------------------------------------------------------------------*/
/// the directories of the libraries of the installation of CPLEX in dir

void add_studio_dirs( std::vector< std::string > & dirs ,
		      const fs::path & dir ) {
 for( const auto p : CPXPlatforms )
  dirs.push_back( ( dir / "cplex" / "bin" / p ).string() );
 }

/*--------------------------------------------------------------------------*/
/// the directories in which the installers of CPLEX put the library:
/// <root>/CPLEX_Studio<version>/cplex/bin/<platform>, the most recent first

void add_install_dirs( std::vector< std::string > & dirs ) {
 for( const char * root : { "/opt/ibm/ILOG" , "/Applications" ,
			    "C:/Program Files/IBM/ILOG" } ) {
  std::error_code ec;
  std::vector< fs::path > found;
  for( fs::directory_iterator it( root , ec ) , end ;
       ( ! ec ) && ( it != end ) ; it.increment( ec ) )
   if( it->path().filename().string().starts_with( "CPLEX_Studio" ) )
    found.push_back( it->path() );
  std::sort( found.rbegin() , found.rend() );
  for( const auto & s : found )
   add_studio_dirs( dirs , s );
  }
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

bool load( std::string & error )
{
 // the CPXMILPSolver of different threads may be constructed together
 static std::mutex mutex;
 std::lock_guard< std::mutex > lock( mutex );

 static bool done = false;
 static bool ok = false;
 static std::string why;
 if( done ) {
  error = why;
  return( ok );
  }
 done = true;

 std::vector< std::string > names;
 if( const char * f = std::getenv( "SMSpp_CPLEX_LIBRARY" ) ; f && *f )
  names.emplace_back( f );
 for( const auto & v : CPXVersions )
  names.push_back( std::string( "cplex" ) + v.first );

 std::vector< std::string > dirs;
 for( const auto & v : CPXVersions )
  if( const char * d = std::getenv(
		     ( std::string( "CPLEX_STUDIO_DIR" ) + v.first ).c_str() ) ;
      d && *d )
   add_studio_dirs( dirs , d );
 if( const char * d = std::getenv( "CPLEX_ROOT" ) ; d && *d )
  add_studio_dirs( dirs , d );
 if( const char * d = std::getenv( "CONDA_PREFIX" ) ; d && *d )
  for( const char * s : { "bin" , "lib" , "Library/bin" } )
   dirs.push_back( ( fs::path( d ) / s ).string() );
 add_install_dirs( dirs );

 const auto oldest = std::to_string( std::end( CPXVersions )[ -1 ].second );
 const auto newest = std::to_string( CPXVersions[ 0 ].second );

 std::string tried;
 const auto lib = SMSpp_load_library( names , dirs , & tried );
 if( ! lib ) {
  why = "no library of CPLEX " + oldest + " to " + newest + " found (tried "
   + tried + "): install CPLEX and set CPLEX_ROOT, or set "
   "SMSpp_CPLEX_LIBRARY to the file of its library";
  error = why;
  return( false );
  }

 std::string missing;
 #define CPX_API_SYMBOL( type , name , args ) \
  name = reinterpret_cast< type ( * ) args >( \
                          SMSpp_library_symbol( lib , #name ) ); \
  if( ! name ) \
   missing += ( missing.empty() ? "" : ", " ) + std::string( #name );
 CPX_API_FUNCTIONS( CPX_API_SYMBOL )
 #undef CPX_API_SYMBOL

 if( ! missing.empty() ) {
  why = "the library of CPLEX has not the functions " + missing;
  error = why;
  return( false );
  }

 // the version is told by an environment
 int status = 0 , version = 0;
 auto env = CPXopenCPLEX( & status );
 if( ! env ) {
  why = "CPXopenCPLEX returned with status " + std::to_string( status );
  error = why;
  return( false );
  }
 CPXversionnumber( env , & version );
 CPXcloseCPLEX( & env );
 if( version < std::end( CPXVersions )[ -1 ].second ) {
  why = "the library of CPLEX is of version " + std::to_string( version ) +
   ", older than the oldest that CPXMILPSolver supports, " + oldest;
  error = why;
  return( false );
  }
 if( version > CPXVersions[ 0 ].second )
  std::cerr << "CPXMILPSolver: warning: the library of CPLEX is of version "
	    << version << ", more recent than those CPXMILPSolver has been "
	    << "tested with (" << oldest << " to " << newest << ")"
	    << std::endl;

 ok = true;
 return( true );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it::CPXMILPSolverAPI )

/*--------------------------------------------------------------------------*/
/*--------------------- End File CPXMILPSolverAPI.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
