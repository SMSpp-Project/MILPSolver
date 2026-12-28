/*--------------------------------------------------------------------------*/
/*------------------------- File CPXMILPSolverAPI.h ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The part of the Callable Library of CPLEX that CPXMILPSolver uses, for
 * the build in which CPXMILPSolver does not link the library of CPLEX but
 * opens it when the first CPXMILPSolver is constructed
 * [MILPSolver_CPLEX_RUNTIME], so that it is built where CPLEX is not there
 * and runs with any version of CPLEX from 12.10 to 22.2 that is there when
 * it is used.
 *
 * The functions, the types and the constants are written here from the
 * reference manual of CPLEX, as lists [the CPX_API_* macros below] that
 * give the name of each and its type or value; in namespace
 * CPXMILPSolverAPI, each function is a pointer, that load() sets to the
 * function of the library, and each constant a constexpr. The lists are
 * also read by a test that, where CPLEX is installed, checks each type and
 * value against the header of CPLEX [see test/test_cpx_api.cpp].
 *
 * Without MILPSolver_CPLEX_RUNTIME the header of CPLEX is included
 * instead, and load() does nothing.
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
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __CPXMILPSOLVERAPI_H
 #define __CPXMILPSOLVERAPI_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <string>

/*--------------------------------------------------------------------------*/
/*--------------------------------- LISTS ----------------------------------*/
/*--------------------------------------------------------------------------*/
/* The functions, as X( <return type> , <name> , ( <arguments> ) ); the
 * names of the arguments are omitted, CPXCENVptr is the environment that
 * the function does not change and CPXCLPptr the problem. */

#define CPX_API_FUNCTIONS( X ) \
 X( int , CPXaddmipstarts , ( CPXCENVptr , CPXLPptr , int , int , \
			     int const * , int const * , double const * , \
			     int const * , char ** ) ) \
 X( int , CPXaddqconstr , ( CPXCENVptr , CPXLPptr , int , int , double , \
			   int , int const * , double const * , int const * , \
			   int const * , double const * , char const * ) ) \
 X( int , CPXaddrows , ( CPXCENVptr , CPXLPptr , int , int , int , \
			double const * , char const * , int const * , \
			int const * , double const * , char ** , \
			char ** ) ) \
 X( int , CPXbaropt , ( CPXCENVptr , CPXLPptr ) ) \
 X( int , CPXbinvcol , ( CPXCENVptr , CPXCLPptr , int , double * ) ) \
 X( void , CPXcallbackabort , ( CPXCALLBACKCONTEXTptr ) ) \
 X( int , CPXcallbackaddusercuts , ( CPXCALLBACKCONTEXTptr , int , int , \
				    double const * , char const * , \
				    int const * , int const * , \
				    double const * , int const * , \
				    int const * ) ) \
 X( int , CPXcallbackgetcandidatepoint , ( CPXCALLBACKCONTEXTptr , \
					  double * , int , int , \
					  double * ) ) \
 X( int , CPXcallbackgetinfodbl , ( CPXCALLBACKCONTEXTptr , \
				   CPXCALLBACKINFO , double * ) ) \
 X( int , CPXcallbackgetinfoint , ( CPXCALLBACKCONTEXTptr , \
				   CPXCALLBACKINFO , CPXINT * ) ) \
 X( int , CPXcallbackgetinfolong , ( CPXCALLBACKCONTEXTptr , \
				    CPXCALLBACKINFO , CPXLONG * ) ) \
 X( int , CPXcallbackgetrelaxationpoint , ( CPXCALLBACKCONTEXTptr , \
					   double * , int , int , \
					   double * ) ) \
 X( int , CPXcallbackrejectcandidate , ( CPXCALLBACKCONTEXTptr , int , \
					int , double const * , \
					char const * , int const * , \
					int const * , double const * ) ) \
 X( int , CPXcallbacksetfunc , ( CPXENVptr , CPXLPptr , CPXLONG , \
				CPXCALLBACKFUNC * , void * ) ) \
 X( int , CPXchgbds , ( CPXCENVptr , CPXLPptr , int , int const * , \
		       char const * , double const * ) ) \
 X( int , CPXchgcoeflist , ( CPXCENVptr , CPXLPptr , int , int const * , \
			    int const * , double const * ) ) \
 X( int , CPXchgctype , ( CPXCENVptr , CPXLPptr , int , int const * , \
			 char const * ) ) \
 X( int , CPXchgobj , ( CPXCENVptr , CPXLPptr , int , int const * , \
		       double const * ) ) \
 X( int , CPXchgobjsen , ( CPXCENVptr , CPXLPptr , int ) ) \
 X( int , CPXchgprobtype , ( CPXCENVptr , CPXLPptr , int ) ) \
 X( int , CPXchgqpcoef , ( CPXCENVptr , CPXLPptr , int , int , double ) ) \
 X( int , CPXchgrhs , ( CPXCENVptr , CPXLPptr , int , int const * , \
		       double const * ) ) \
 X( int , CPXchgrngval , ( CPXCENVptr , CPXLPptr , int , int const * , \
			  double const * ) ) \
 X( int , CPXchgsense , ( CPXCENVptr , CPXLPptr , int , int const * , \
			 char const * ) ) \
 X( CPXLPptr , CPXcloneprob , ( CPXCENVptr , CPXCLPptr , int * ) ) \
 X( int , CPXcloseCPLEX , ( CPXENVptr * ) ) \
 X( int , CPXcopybase , ( CPXCENVptr , CPXLPptr , int const * , \
			 int const * ) ) \
 X( int , CPXcopyctype , ( CPXCENVptr , CPXLPptr , char const * ) ) \
 X( int , CPXcopylp , ( CPXCENVptr , CPXLPptr , int , int , int , \
		       double const * , double const * , char const * , \
		       int const * , int const * , int const * , \
		       double const * , double const * , double const * , \
		       double const * ) ) \
 X( int , CPXcopylpwnames , ( CPXCENVptr , CPXLPptr , int , int , int , \
			     double const * , double const * , char const * , \
			     int const * , int const * , int const * , \
			     double const * , double const * , \
			     double const * , double const * , char ** , \
			     char ** ) ) \
 X( int , CPXcopyqpsep , ( CPXCENVptr , CPXLPptr , double const * ) ) \
 X( int , CPXcopyquad , ( CPXCENVptr , CPXLPptr , int const * , \
			 int const * , int const * , double const * ) ) \
 X( CPXLPptr , CPXcreateprob , ( CPXCENVptr , int * , char const * ) ) \
 X( int , CPXdelcols , ( CPXCENVptr , CPXLPptr , int , int ) ) \
 X( int , CPXdelqconstrs , ( CPXCENVptr , CPXLPptr , int , int ) ) \
 X( int , CPXdelrows , ( CPXCENVptr , CPXLPptr , int , int ) ) \
 X( int , CPXdelsetcols , ( CPXCENVptr , CPXLPptr , int * ) ) \
 X( int , CPXdelsetrows , ( CPXCENVptr , CPXLPptr , int * ) ) \
 X( int , CPXdjfrompi , ( CPXCENVptr , CPXCLPptr , double const * , \
			 double * ) ) \
 X( int , CPXdualfarkas , ( CPXCENVptr , CPXCLPptr , double * , \
			   double * ) ) \
 X( int , CPXftran , ( CPXCENVptr , CPXCLPptr , double * ) ) \
 X( int , CPXfreeprob , ( CPXCENVptr , CPXLPptr * ) ) \
 X( int , CPXgetax , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXgetbase , ( CPXCENVptr , CPXCLPptr , int * , int * ) ) \
 X( int , CPXgetbestobjval , ( CPXCENVptr , CPXCLPptr , double * ) ) \
 X( int , CPXgetbhead , ( CPXCENVptr , CPXCLPptr , int * , double * ) ) \
 X( int , CPXgetcols , ( CPXCENVptr , CPXCLPptr , int * , int * , int * , \
			double * , int , int * , int , int ) ) \
 X( int , CPXgetdblparam , ( CPXCENVptr , int , double * ) ) \
 X( int , CPXgetdj , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXgetintparam , ( CPXCENVptr , int , CPXINT * ) ) \
 X( int , CPXgetlb , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXgetlongparam , ( CPXCENVptr , int , CPXLONG * ) ) \
 X( int , CPXgetnodecnt , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnodeleftcnt , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnumbin , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnumcols , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnumint , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnumqconstrs , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnumqpnz , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnumquad , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetnumrows , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetobj , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXgetobjoffset , ( CPXCENVptr , CPXCLPptr , double * ) ) \
 X( int , CPXgetobjsen , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetobjval , ( CPXCENVptr , CPXCLPptr , double * ) ) \
 X( int , CPXgetparamhiername , ( CPXCENVptr , int , char * ) ) \
 X( int , CPXgetparamname , ( CPXCENVptr , int , char * ) ) \
 X( int , CPXgetparamnum , ( CPXCENVptr , char const * , int * ) ) \
 X( int , CPXgetparamtype , ( CPXCENVptr , int , int * ) ) \
 X( int , CPXgetpi , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXgetprobtype , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetqconstr , ( CPXCENVptr , CPXCLPptr , int * , int * , \
			   double * , char * , int * , double * , int , \
			   int * , int * , int * , double * , int , \
			   int * , int ) ) \
 X( int , CPXgetqconstrdslack , ( CPXCENVptr , CPXCLPptr , int , int * , \
				 int * , double * , int , int * ) ) \
 X( int , CPXgetqpcoef , ( CPXCENVptr , CPXCLPptr , int , int , \
			  double * ) ) \
 X( int , CPXgetquad , ( CPXCENVptr , CPXCLPptr , int * , int * , int * , \
			double * , int , int * , int , int ) ) \
 X( int , CPXgetray , ( CPXCENVptr , CPXCLPptr , double * ) ) \
 X( int , CPXgetrhs , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXgetrngval , ( CPXCENVptr , CPXCLPptr , double * , int , \
			  int ) ) \
 X( int , CPXgetsense , ( CPXCENVptr , CPXCLPptr , char * , int , int ) ) \
 X( int , CPXgetsolnpoolnumsolns , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetsolnpoolx , ( CPXCENVptr , CPXCLPptr , int , double * , \
			     int , int ) ) \
 X( int , CPXgetstat , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgetstrparam , ( CPXCENVptr , int , char * ) ) \
 X( int , CPXgetsubstat , ( CPXCENVptr , CPXCLPptr ) ) \
 X( int , CPXgettime , ( CPXCENVptr , double * ) ) \
 X( int , CPXgetub , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXgetx , ( CPXCENVptr , CPXCLPptr , double * , int , int ) ) \
 X( int , CPXinfodblparam , ( CPXCENVptr , int , double * , double * , \
			     double * ) ) \
 X( int , CPXinfointparam , ( CPXCENVptr , int , CPXINT * , CPXINT * , \
			     CPXINT * ) ) \
 X( int , CPXinfolongparam , ( CPXCENVptr , int , CPXLONG * , \
			      CPXLONG * , CPXLONG * ) ) \
 X( int , CPXinfostrparam , ( CPXCENVptr , int , char * ) ) \
 X( int , CPXlpopt , ( CPXCENVptr , CPXLPptr ) ) \
 X( int , CPXmipopt , ( CPXCENVptr , CPXLPptr ) ) \
 X( int , CPXnewcols , ( CPXCENVptr , CPXLPptr , int , double const * , \
			double const * , double const * , char const * , \
			char ** ) ) \
 X( CPXENVptr , CPXopenCPLEX , ( int * ) ) \
 X( int , CPXqpopt , ( CPXCENVptr , CPXLPptr ) ) \
 X( int , CPXsetdblparam , ( CPXENVptr , int , double ) ) \
 X( int , CPXsetintparam , ( CPXENVptr , int , CPXINT ) ) \
 X( int , CPXsetlogfilename , ( CPXCENVptr , char const * , \
			       char const * ) ) \
 X( int , CPXsetlongparam , ( CPXENVptr , int , CPXLONG ) ) \
 X( int , CPXsetstrparam , ( CPXENVptr , int , char const * ) ) \
 X( int , CPXsolninfo , ( CPXCENVptr , CPXCLPptr , int * , int * , int * , \
			 int * ) ) \
 X( int , CPXversionnumber , ( CPXCENVptr , int * ) ) \
 X( int , CPXwriteprob , ( CPXCENVptr , CPXCLPptr , char const * , \
			  char const * ) )

/* The constants, as X( <type> , <name> , <value> ): the statuses of the
 * solutions, the error codes, the problem types, the parameters and their
 * values, the contexts of the callbacks and what they are asked. */

#define CPX_API_CONSTANTS( X ) \
 X( int , CPX_STAT_OPTIMAL , 1 ) \
 X( int , CPX_STAT_UNBOUNDED , 2 ) \
 X( int , CPX_STAT_INFEASIBLE , 3 ) \
 X( int , CPX_STAT_INForUNBD , 4 ) \
 X( int , CPX_STAT_OPTIMAL_INFEAS , 5 ) \
 X( int , CPX_STAT_NUM_BEST , 6 ) \
 X( int , CPX_STAT_ABORT_IT_LIM , 10 ) \
 X( int , CPX_STAT_ABORT_TIME_LIM , 11 ) \
 X( int , CPX_STAT_ABORT_OBJ_LIM , 12 ) \
 X( int , CPX_STAT_ABORT_USER , 13 ) \
 X( int , CPX_STAT_OPTIMAL_FACE_UNBOUNDED , 20 ) \
 X( int , CPX_STAT_ABORT_PRIM_OBJ_LIM , 21 ) \
 X( int , CPX_STAT_ABORT_DUAL_OBJ_LIM , 22 ) \
 X( int , CPX_STAT_ABORT_DETTIME_LIM , 25 ) \
 X( int , CPX_STAT_BENDERS_NUM_BEST , 41 ) \
 X( int , CPXMIP_OPTIMAL , 101 ) \
 X( int , CPXMIP_OPTIMAL_TOL , 102 ) \
 X( int , CPXMIP_INFEASIBLE , 103 ) \
 X( int , CPXMIP_SOL_LIM , 104 ) \
 X( int , CPXMIP_NODE_LIM_FEAS , 105 ) \
 X( int , CPXMIP_NODE_LIM_INFEAS , 106 ) \
 X( int , CPXMIP_TIME_LIM_FEAS , 107 ) \
 X( int , CPXMIP_TIME_LIM_INFEAS , 108 ) \
 X( int , CPXMIP_FAIL_FEAS , 109 ) \
 X( int , CPXMIP_FAIL_INFEAS , 110 ) \
 X( int , CPXMIP_MEM_LIM_FEAS , 111 ) \
 X( int , CPXMIP_MEM_LIM_INFEAS , 112 ) \
 X( int , CPXMIP_ABORT_FEAS , 113 ) \
 X( int , CPXMIP_ABORT_INFEAS , 114 ) \
 X( int , CPXMIP_OPTIMAL_INFEAS , 115 ) \
 X( int , CPXMIP_FAIL_FEAS_NO_TREE , 116 ) \
 X( int , CPXMIP_FAIL_INFEAS_NO_TREE , 117 ) \
 X( int , CPXMIP_UNBOUNDED , 118 ) \
 X( int , CPXMIP_INForUNBD , 119 ) \
 X( int , CPXMIP_DETTIME_LIM_FEAS , 131 ) \
 X( int , CPXMIP_DETTIME_LIM_INFEAS , 132 ) \
 X( int , CPXMIP_ABORT_RELAXATION_UNBOUNDED , 133 ) \
 X( int , CPXERR_INDEX_RANGE , 1200 ) \
 X( int , CPXERR_THREAD_FAILED , 1234 ) \
 X( int , CPXERR_NOT_MIP , 3003 ) \
 X( int , CPXERR_SUBPROB_SOLVE , 3019 ) \
 X( int , CPXERR_Q_NOT_POS_DEF , 5002 ) \
 X( int , CPXPROB_LP , 0 ) \
 X( int , CPXPROB_MILP , 1 ) \
 X( int , CPXPROB_FIXEDMILP , 3 ) \
 X( int , CPXPROB_QP , 5 ) \
 X( int , CPXPROB_MIQP , 7 ) \
 X( int , CPXPROB_FIXEDMIQP , 8 ) \
 X( int , CPXPROB_QCP , 10 ) \
 X( int , CPXPROB_MIQCP , 11 ) \
 X( int , CPXPARAM_Advance , 1001 ) \
 X( int , CPXPARAM_Simplex_Tolerances_Optimality , 1014 ) \
 X( int , CPXPARAM_Simplex_Tolerances_Feasibility , 1016 ) \
 X( int , CPXPARAM_Simplex_Limits_Iterations , 1020 ) \
 X( int , CPXPARAM_Simplex_Limits_LowerObj , 1025 ) \
 X( int , CPXPARAM_Simplex_Limits_UpperObj , 1026 ) \
 X( int , CPXPARAM_ScreenOutput , 1035 ) \
 X( int , CPXPARAM_TimeLimit , 1039 ) \
 X( int , CPXPARAM_Read_DataCheck , 1056 ) \
 X( int , CPXPARAM_LPMethod , 1062 ) \
 X( int , CPXPARAM_QPMethod , 1063 ) \
 X( int , CPXPARAM_Threads , 1067 ) \
 X( int , CPXPARAM_MIP_Tolerances_LowerCutoff , 2006 ) \
 X( int , CPXPARAM_MIP_Tolerances_UpperCutoff , 2007 ) \
 X( int , CPXPARAM_MIP_Tolerances_AbsMIPGap , 2008 ) \
 X( int , CPXPARAM_MIP_Tolerances_MIPGap , 2009 ) \
 X( int , CPXPARAM_MIP_Tolerances_Integrality , 2010 ) \
 X( int , CPXPARAM_MIP_Limits_Nodes , 2017 ) \
 X( int , CPXPARAM_MIP_Pool_Capacity , 2103 ) \
 X( int , CPXPARAM_MIP_Pool_RelGap , 2105 ) \
 X( int , CPXPARAM_MIP_Pool_AbsGap , 2106 ) \
 X( int , CPX_PARAMTYPE_INT , 1 ) \
 X( int , CPX_PARAMTYPE_LONG , 4 ) \
 X( int , CPX_STR_PARAM_MAX , 512 ) \
 X( int , CPX_DATACHECK_WARN , 1 ) \
 X( int , CPX_MAX , -1 ) \
 X( int , CPX_MIN , 1 ) \
 X( int , CPX_ALG_AUTOMATIC , 0 ) \
 X( int , CPX_ALG_DUAL , 2 ) \
 X( int , CPX_ALG_BARRIER , 4 ) \
 X( int , CPX_AT_LOWER , 0 ) \
 X( int , CPX_BASIC , 1 ) \
 X( int , CPX_AT_UPPER , 2 ) \
 X( int , CPX_FREE_SUPER , 3 ) \
 X( int , CPX_BASIC_SOLN , 1 ) \
 X( int , CPX_NONBASIC_SOLN , 2 ) \
 X( int , CPX_PRIMAL_SOLN , 3 ) \
 X( int , CPX_USECUT_FORCE , 0 ) \
 X( int , CPX_USECUT_PURGE , 1 ) \
 X( int , CPX_USECUT_FILTER , 2 ) \
 X( CPXLONG , CPX_CALLBACKCONTEXT_LOCAL_PROGRESS , 0x0008 ) \
 X( CPXLONG , CPX_CALLBACKCONTEXT_GLOBAL_PROGRESS , 0x0010 ) \
 X( CPXLONG , CPX_CALLBACKCONTEXT_CANDIDATE , 0x0020 ) \
 X( CPXLONG , CPX_CALLBACKCONTEXT_RELAXATION , 0x0040 ) \
 X( CPXLONG , CPX_CALLBACKCONTEXT_BRANCHING , 0x0080 ) \
 X( CPXCALLBACKINFO , CPXCALLBACKINFO_NODECOUNT , 1 ) \
 X( CPXCALLBACKINFO , CPXCALLBACKINFO_BEST_SOL , 3 ) \
 X( CPXCALLBACKINFO , CPXCALLBACKINFO_BEST_BND , 4 ) \
 X( CPXCALLBACKINFO , CPXCALLBACKINFO_FEASIBLE , 6 ) \
 X( CPXCALLBACKINFO , CPXCALLBACKINFO_NODEUID , 9 ) \
 X( CPXCALLBACKINFO , CPXCALLBACKINFO_NODEDEPTH , 10 ) \
 X( CPXCALLBACKINFO , CPXCALLBACKINFO_NODESLEFT , 14 ) \
 X( double , CPX_INFBOUND , 1.0E+20 )

/*--------------------------------------------------------------------------*/
/*------------------------------- THE API ----------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef CPX_API_LISTS_ONLY

#if MILPSolver_CPLEX_RUNTIME

/* the types of CPLEX, declared as its header does */
typedef struct cpxenv * CPXENVptr;
typedef struct cpxenv const * CPXCENVptr;
typedef struct cpxlp * CPXLPptr;
typedef struct cpxlp const * CPXCLPptr;
typedef struct cpxcallbackcontext * CPXCALLBACKCONTEXTptr;
typedef int CPXINT;
typedef long long CPXLONG;

/* the oldest version of CPLEX that CPXMILPSolver supports, as the header
 * of CPLEX writes its own, for the code that differs with the version */
#define CPX_VERSION 12100000

namespace SMSpp_di_unipi_it::CPXMILPSolverAPI {

/* what a callback of CPLEX is asked [see CPXcallbackgetinfo*()], an
 * enumeration in the header of CPLEX, passed as an int */
using CPXCALLBACKINFO = int;

/* the function that CPLEX calls back [see CPXcallbacksetfunc()] */
using CPXCALLBACKFUNC = int ( CPXCALLBACKCONTEXTptr , CPXLONG , void * );

#define CPX_API_POINTER( type , name , args ) extern type ( * name ) args;
 CPX_API_FUNCTIONS( CPX_API_POINTER )
#undef CPX_API_POINTER

#define CPX_API_CONSTANT( type , name , value ) \
 inline constexpr type name = value;
 CPX_API_CONSTANTS( CPX_API_CONSTANT )
#undef CPX_API_CONSTANT

/*--------------------------------------------------------------------------*/
/// opens the library of CPLEX and sets the functions, the first time
/** The library is the first that is found, among those of the versions
 * of CPLEX from the most recent to the oldest one that CPXMILPSolver
 * supports [see CPXMILPSolverAPI.cpp], of
 *
 * - the file in the environment variable SMSpp_CPLEX_LIBRARY, if any;
 *
 * - the directories of CPLEX_STUDIO_DIR<version> (that the installer of
 *   CPLEX sets) and of CPLEX_ROOT;
 *
 * - the directories bin, lib and Library/bin of CONDA_PREFIX, where the
 *   package cplex of conda puts it;
 *
 * - those in which the system looks for the libraries of a program;
 *
 * - those in which the installers of CPLEX put it.
 *
 * Returns true if all the functions are there and the version is one that
 * CPXMILPSolver supports, otherwise false with what went wrong in error. */

bool load( std::string & error );

}  // end( namespace SMSpp_di_unipi_it::CPXMILPSolverAPI )

#else

#include <ilcplex/cplex.h>

namespace SMSpp_di_unipi_it::CPXMILPSolverAPI {

/// the library is linked, so there is nothing to open
inline bool load( std::string & ) { return( true ); }

}  // end( namespace SMSpp_di_unipi_it::CPXMILPSolverAPI )

#endif

#endif  // CPX_API_LISTS_ONLY

/*--------------------------------------------------------------------------*/

#endif  /* CPXMILPSolverAPI.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File CPXMILPSolverAPI.h -----------------------*/
/*--------------------------------------------------------------------------*/
