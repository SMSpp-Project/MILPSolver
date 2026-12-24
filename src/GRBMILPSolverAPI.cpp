/*--------------------------------------------------------------------------*/
/*------------------------ File GRBMILPSolverAPI.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The functions of the C API of Gurobi that GRBMILPSolver uses, as
 * pointers to those of the library of Gurobi, which load() opens [see
 * GRBMILPSolverAPI.h]. Built only with MILPSolver_GUROBI_RUNTIME.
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
#include <vector>

#include <SMSFactory.h>

#include "GRBMILPSolverAPI.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

namespace fs = std::filesystem;

namespace SMSpp_di_unipi_it::GRBMILPSolverAPI {

/*--------------------------------------------------------------------------*/
/*------------------------------ THE POINTERS ------------------------------*/
/*--------------------------------------------------------------------------*/

#define GRB_API_POINTER( type , name , args ) type ( * name ) args = nullptr;
 GRB_API_FUNCTIONS( GRB_API_POINTER )
 GRB_API_MACRO_FUNCTIONS( GRB_API_POINTER )
#undef GRB_API_POINTER

/*--------------------------------------------------------------------------*/
/*--------------------------------- LOCALS ---------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the major versions of Gurobi that GRBMILPSolver supports, the most
/// recent first, which is the order in which their libraries are tried
constexpr int GRBFirstMajor = 11;
constexpr int GRBLastMajor = 14;

/*--------------------------------------------------------------------------*/
/// the directories of a variable of the environment, if it is set

void add_env_dirs( std::vector< std::string > & dirs , const char * var ,
		   std::initializer_list< const char * > subdirs ) {
 if( const char * v = std::getenv( var ) ; v && *v )
  for( const auto s : subdirs )
   dirs.push_back( ( fs::path( v ) / s ).string() );
 }

/*--------------------------------------------------------------------------*/
/// the directories of the library in a directory of Gurobi, the one that
/// holds that of the platform: <dir>/<platform>/{lib,bin}

void add_platform_dirs( std::vector< std::string > & dirs ,
			const fs::path & dir ) {
 for( const char * p : { "linux64" , "armlinux64" , "macos_universal2" ,
			 "win64" } )
  for( const char * s : { "lib" , "bin" } )
   dirs.push_back( ( dir / p / s ).string() );
 }

/*--------------------------------------------------------------------------*/
/// the directories in which the installers of Gurobi, and that of
/// MILPSolver where it cannot write in the system, put the library:
/// <root>/gurobi*/<platform>/{lib,bin}, the most recent first

void add_install_dirs( std::vector< std::string > & dirs ) {
 std::vector< std::string > roots = { "/opt" , "/Library" , "C:/" ,
				      "C:/Program Files" };
 for( const char * var : { "HOME" , "USERPROFILE" } )
  if( const char * v = std::getenv( var ) ; v && *v )
   roots.emplace_back( v );
 for( const auto & root : roots ) {
  std::error_code ec;
  std::vector< fs::path > found;
  for( fs::directory_iterator it( root , ec ) , end ;
       ( ! ec ) && ( it != end ) ; it.increment( ec ) )
   if( it->path().filename().string().starts_with( "gurobi" ) )
    found.push_back( it->path() );
  std::sort( found.rbegin() , found.rend() );
  for( const auto & g : found )
   add_platform_dirs( dirs , g );
  }
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

bool load( std::string & error )
{
 static bool done = false;
 static bool ok = false;
 static std::string why;
 if( done ) {
  error = why;
  return( ok );
  }
 done = true;

 std::vector< std::string > names;
 if( const char * f = std::getenv( "SMSpp_GUROBI_LIBRARY" ) ; f && *f )
  names.emplace_back( f );
 for( int v = GRBLastMajor ; v >= GRBFirstMajor ; --v )
  names.push_back( "gurobi" + std::to_string( v ) + "0" );

 std::vector< std::string > dirs;
 add_env_dirs( dirs , "GUROBI_HOME" , { "lib" , "bin" } );
 if( const char * d = std::getenv( "GUROBI_ROOT" ) ; d && *d )
  add_platform_dirs( dirs , d );
 add_env_dirs( dirs , "CONDA_PREFIX" , { "lib" , "Library/bin" } );
 add_install_dirs( dirs );

 std::string tried;
 const auto lib = SMSpp_load_library( names , dirs , & tried );
 if( ! lib ) {
  why = "no library of Gurobi " + std::to_string( GRBFirstMajor ) + " to "
   + std::to_string( GRBLastMajor ) + " found (tried " + tried +
   "): install Gurobi and set GUROBI_HOME (its directory of the platform) "
   "or GUROBI_ROOT (the one that holds it), or set SMSpp_GUROBI_LIBRARY to "
   "the file of its library";
  error = why;
  return( false );
  }

 std::string missing;
 #define GRB_API_SYMBOL( type , name , args ) \
  name = reinterpret_cast< type ( * ) args >( \
                          SMSpp_library_symbol( lib , #name ) ); \
  if( ! name ) \
   missing += ( missing.empty() ? "" : ", " ) + std::string( #name );
 GRB_API_FUNCTIONS( GRB_API_SYMBOL )
 GRB_API_MACRO_FUNCTIONS( GRB_API_SYMBOL )
 #undef GRB_API_SYMBOL

 if( ! missing.empty() ) {
  why = "the library of Gurobi has not the functions " + missing;
  error = why;
  return( false );
  }

 int major = 0 , minor = 0 , technical = 0;
 GRBversion( & major , & minor , & technical );
 const auto version = std::to_string( major ) + "." +
  std::to_string( minor ) + "." + std::to_string( technical );
 if( major < GRBFirstMajor ) {
  why = "the library of Gurobi is of version " + version +
   ", older than the oldest that GRBMILPSolver supports, " +
   std::to_string( GRBFirstMajor ) + ".0.0";
  error = why;
  return( false );
  }
 if( major > GRBLastMajor )
  std::cerr << "GRBMILPSolver: warning: the library of Gurobi is of version "
	    << version << ", more recent than those GRBMILPSolver has been "
	    << "tested with (" << GRBFirstMajor << " to " << GRBLastMajor
	    << ")" << std::endl;

 ok = true;
 return( true );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it::GRBMILPSolverAPI )

/*--------------------------------------------------------------------------*/
/*--------------------- End File GRBMILPSolverAPI.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
