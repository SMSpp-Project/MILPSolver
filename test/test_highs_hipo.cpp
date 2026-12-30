/*--------------------------------------------------------------------------*/
/*------------------------ File test_highs_hipo.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the HiGHS that MILPSolver is built with solves a convex QP by
 * HiPO, its interior point, when "solver hipo" asks for it, as the
 * configurations of HiGHSMILPSolver for the QPs do (e.g., MPBCfg-HiGHS.txt
 * of the tester of MasterProblemBlock): min x_0^2 + x_1^2 - x_0 - x_1 s.t.
 * x_0 + x_1 >= 2, 0 <= x <= 10, whose optimum is x = ( 1 , 1 ) of value 0,
 * has to be solved with iterations of the interior point and none of the
 * active set. A HiGHS 1.15 built without BUILD_SHARED_EXTRAS_LIB=OFF has
 * HiPO in a library of its own, libhighs_extras, that its install leaves
 * out, and falls back to the active set, which fails on some masters of a
 * bundle method; a HiGHS before 1.14, which has no HiPO, skips the test.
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

#include <interfaces/highs_c_api.h>

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 if( ( Highs_versionMajor() == 1 ) && ( Highs_versionMinor() < 14 ) ) {
  std::cout << "HiGHS " << Highs_version() << " has no HiPO: skipped"
	    << std::endl;
  return( 0 );
  }

 void * highs = Highs_create();
 Highs_setBoolOptionValue( highs , "output_flag" , 0 );
 Highs_setStringOptionValue( highs , "solver" , "hipo" );

 const double inf = Highs_getInfinity( highs );
 const double cost[] = { -1 , -1 };
 const double lower[] = { 0 , 0 };
 const double upper[] = { 10 , 10 };
 const double row_lower[] = { 2 };
 const double row_upper[] = { inf };
 const HighsInt a_start[] = { 0 , 1 };
 const HighsInt a_index[] = { 0 , 0 };
 const double a_value[] = { 1 , 1 };
 const HighsInt q_start[] = { 0 , 1 };
 const HighsInt q_index[] = { 0 , 1 };
 const double q_value[] = { 2 , 2 };
 Highs_passModel( highs , 2 , 1 , 2 , 2 , kHighsMatrixFormatColwise ,
		  kHighsHessianFormatTriangular , kHighsObjSenseMinimize , 0 ,
		  cost , lower , upper , row_lower , row_upper , a_start ,
		  a_index , a_value , q_start , q_index , q_value , nullptr );
 Highs_run( highs );

 const HighsInt status = Highs_getModelStatus( highs );
 HighsInt ipm_iter = 0;
 HighsInt qp_iter = 0;
 Highs_getIntInfoValue( highs , "ipm_iteration_count" , & ipm_iter );
 Highs_getIntInfoValue( highs , "qp_iteration_count" , & qp_iter );
 const double value = Highs_getObjectiveValue( highs );
 Highs_destroy( highs );

 const bool ok = ( status == kHighsModelStatusOptimal ) && ( ipm_iter > 0 )
                 && ( qp_iter == 0 ) && ( std::abs( value ) <= 1e-6 );
 std::cout << "HiGHS " << Highs_version() << ": status " << status
	   << ", value " << value << ", " << ipm_iter
	   << " iterations of the interior point, " << qp_iter
	   << " of the active set -> " << ( ok ? "OK" : "Error" ) << std::endl;
 if( ! ok )
  std::cout << "HiPO is not in this HiGHS: build HiGHS with HIPO=ON and,"
               " from 1.15 on, BUILD_SHARED_EXTRAS_LIB=OFF, as"
               " tools/install_milp_backends.sh does" << std::endl;

 std::cout << ( ok ? "All tests passed!!" : "Shit happened!!" )
	   << std::endl;
 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_highs_hipo.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
