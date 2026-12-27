/*--------------------------------------------------------------------------*/
/*------------------------- File GRBMILPSolverAPI.h ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The part of the C API of Gurobi that GRBMILPSolver uses, for the build
 * in which GRBMILPSolver does not link the library of Gurobi but opens it
 * when the first GRBMILPSolver is constructed [MILPSolver_GUROBI_RUNTIME],
 * so that it is built where Gurobi is not there and runs with any version
 * of Gurobi from 11 to 14 that is there when it is used.
 *
 * The functions and the constants are written here from the reference
 * manual of Gurobi, as lists [the GRB_API_* macros below] that give the
 * name of each and its type or value; in namespace GRBMILPSolverAPI, each
 * function is a pointer, that load() sets to the function of the library,
 * and each constant a constexpr. The lists are also read by a test that,
 * where Gurobi is installed, checks each type and value against the header
 * of Gurobi [see test/test_grb_api.cpp].
 *
 * Without MILPSolver_GUROBI_RUNTIME the header of Gurobi is included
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

#ifndef __GRBMILPSOLVERAPI_H
 #define __GRBMILPSOLVERAPI_H
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <string>

/*--------------------------------------------------------------------------*/
/*--------------------------------- LISTS ----------------------------------*/
/*--------------------------------------------------------------------------*/
/* The functions, as X( <return type> , <name> , ( <arguments> ) ). */

#define GRB_API_FUNCTIONS( X ) \
 X( int , GRBaddconstr , ( GRBmodel * , int , int * , double * , char , \
			  double , const char * ) ) \
 X( int , GRBaddconstrs , ( GRBmodel * , int , int , int * , int * , \
			   double * , char * , double * , char ** ) ) \
 X( int , GRBaddqconstr , ( GRBmodel * , int , int * , double * , int , \
			   int * , int * , double * , char , double , \
			   const char * ) ) \
 X( int , GRBaddqpterms , ( GRBmodel * , int , int * , int * , double * ) ) \
 X( int , GRBaddrangeconstr , ( GRBmodel * , int , int * , double * , \
			       double , double , const char * ) ) \
 X( int , GRBaddvar , ( GRBmodel * , int , int * , double * , double , \
		       double , double , char , const char * ) ) \
 X( int , GRBaddvars , ( GRBmodel * , int , int , int * , int * , \
			double * , double * , double * , double * , char * , \
			char ** ) ) \
 X( int , GRBcbcut , ( void * , int , const int * , const double * , char , \
		      double ) ) \
 X( int , GRBcbget , ( void * , int , int , void * ) ) \
 X( int , GRBcblazy , ( void * , int , const int * , const double * , \
		       char , double ) ) \
 X( int , GRBcbsolution , ( void * , const double * , double * ) ) \
 X( int , GRBchgcoeffs , ( GRBmodel * , int , int * , int * , double * ) ) \
 X( GRBmodel * , GRBcopymodel , ( GRBmodel * ) ) \
 X( int , GRBcopymodeltoenv , ( GRBmodel * , GRBenv * , GRBmodel ** ) ) \
 X( int , GRBdelconstrs , ( GRBmodel * , int , int * ) ) \
 X( int , GRBdelqconstrs , ( GRBmodel * , int , int * ) ) \
 X( int , GRBdelvars , ( GRBmodel * , int , int * ) ) \
 X( void , GRBfreeenv , ( GRBenv * ) ) \
 X( int , GRBfreemodel , ( GRBmodel * ) ) \
 X( int , GRBFSolve , ( GRBmodel * , GRBsvec * , GRBsvec * ) ) \
 X( int , GRBgetBasisHead , ( GRBmodel * , int * ) ) \
 X( int , GRBgetcharattrarray , ( GRBmodel * , const char * , int , int , \
				 char * ) ) \
 X( int , GRBgetcharattrelement , ( GRBmodel * , const char * , int , \
				   char * ) ) \
 X( int , GRBgetcoeff , ( GRBmodel * , int , int , double * ) ) \
 X( int , GRBgetdblattr , ( GRBmodel * , const char * , double * ) ) \
 X( int , GRBgetdblattrarray , ( GRBmodel * , const char * , int , int , \
				double * ) ) \
 X( int , GRBgetdblattrelement , ( GRBmodel * , const char * , int , \
				  double * ) ) \
 X( int , GRBgetdblattrlist , ( GRBmodel * , const char * , int , int * , \
			       double * ) ) \
 X( int , GRBgetdblparam , ( GRBenv * , const char * , double * ) ) \
 X( int , GRBgetdblparaminfo , ( GRBenv * , const char * , double * , \
				double * , double * , double * ) ) \
 X( GRBenv * , GRBgetenv , ( GRBmodel * ) ) \
 X( int , GRBgetintattr , ( GRBmodel * , const char * , int * ) ) \
 X( int , GRBgetintattrarray , ( GRBmodel * , const char * , int , int , \
				int * ) ) \
 X( int , GRBgetintattrelement , ( GRBmodel * , const char * , int , \
				  int * ) ) \
 X( int , GRBgetintparam , ( GRBenv * , const char * , int * ) ) \
 X( int , GRBgetnumparams , ( GRBenv * ) ) \
 X( int , GRBgetparamname , ( GRBenv * , int , char ** ) ) \
 X( int , GRBgetparamtype , ( GRBenv * , const char * ) ) \
 X( int , GRBgetq , ( GRBmodel * , int * , int * , int * , double * ) ) \
 X( int , GRBgetstrattr , ( GRBmodel * , const char * , char ** ) ) \
 X( int , GRBgetstrparam , ( GRBenv * , const char * , char * ) ) \
 X( int , GRBgetvars , ( GRBmodel * , int * , int * , int * , double * , \
			int , int ) ) \
 X( void , GRBmsg , ( GRBenv * , const char * ) ) \
 X( int , GRBnewmodel , ( GRBenv * , GRBmodel ** , const char * , int , \
			 double * , double * , double * , char * , \
			 char ** ) ) \
 X( int , GRBoptimize , ( GRBmodel * ) ) \
 X( int , GRBreset , ( GRBmodel * , int ) ) \
 X( int , GRBsetcallbackfunc , ( GRBmodel * , \
				int ( * )( GRBmodel * , void * , int , \
					   void * ) , void * ) ) \
 X( int , GRBsetcharattrelement , ( GRBmodel * , const char * , int , \
				   char ) ) \
 X( int , GRBsetcharattrlist , ( GRBmodel * , const char * , int , int * , \
				char * ) ) \
 X( int , GRBsetdblattrelement , ( GRBmodel * , const char * , int , \
				  double ) ) \
 X( int , GRBsetdblattrlist , ( GRBmodel * , const char * , int , int * , \
			       double * ) ) \
 X( int , GRBsetdblparam , ( GRBenv * , const char * , double ) ) \
 X( int , GRBsetintattr , ( GRBmodel * , const char * , int ) ) \
 X( int , GRBsetintattrarray , ( GRBmodel * , const char * , int , int , \
				int * ) ) \
 X( int , GRBsetintparam , ( GRBenv * , const char * , int ) ) \
 X( int , GRBsetstrattr , ( GRBmodel * , const char * , const char * ) ) \
 X( int , GRBsetstrparam , ( GRBenv * , const char * , const char * ) ) \
 X( int , GRBstartenv , ( GRBenv * ) ) \
 X( void , GRBterminate , ( GRBmodel * ) ) \
 X( int , GRBupdatemodel , ( GRBmodel * ) ) \
 X( void , GRBversion , ( int * , int * , int * ) ) \
 X( int , GRBwrite , ( GRBmodel * , const char * ) )

/* The functions that the header of Gurobi has as macros, and the test
 * cannot check: GRBemptyenv() is a macro there, that also gives the version
 * of the header to the library; the library has the function as well. */

#define GRB_API_MACRO_FUNCTIONS( X ) \
 X( int , GRBemptyenv , ( GRBenv ** ) )

/* The constants, as X( <type> , <name> , <value> ): the status codes, the
 * error codes, the codes of the callbacks, the values of the attributes
 * and of the parameters, and the names of the attributes and of the
 * parameters (that Gurobi reads whatever their case). */

#define GRB_API_CONSTANTS( X ) \
 X( int , GRB_LOADED , 1 ) \
 X( int , GRB_OPTIMAL , 2 ) \
 X( int , GRB_INFEASIBLE , 3 ) \
 X( int , GRB_INF_OR_UNBD , 4 ) \
 X( int , GRB_UNBOUNDED , 5 ) \
 X( int , GRB_CUTOFF , 6 ) \
 X( int , GRB_ITERATION_LIMIT , 7 ) \
 X( int , GRB_NODE_LIMIT , 8 ) \
 X( int , GRB_TIME_LIMIT , 9 ) \
 X( int , GRB_SOLUTION_LIMIT , 10 ) \
 X( int , GRB_INTERRUPTED , 11 ) \
 X( int , GRB_NUMERIC , 12 ) \
 X( int , GRB_SUBOPTIMAL , 13 ) \
 X( int , GRB_INPROGRESS , 14 ) \
 X( int , GRB_USER_OBJ_LIMIT , 15 ) \
 X( int , GRB_WORK_LIMIT , 16 ) \
 X( int , GRB_MEM_LIMIT , 17 ) \
 X( int , GRB_ERROR_OUT_OF_MEMORY , 10001 ) \
 X( int , GRB_ERROR_NULL_ARGUMENT , 10002 ) \
 X( int , GRB_ERROR_INVALID_ARGUMENT , 10003 ) \
 X( int , GRB_ERROR_UNKNOWN_ATTRIBUTE , 10004 ) \
 X( int , GRB_ERROR_DATA_NOT_AVAILABLE , 10005 ) \
 X( int , GRB_ERROR_INDEX_OUT_OF_RANGE , 10006 ) \
 X( int , GRB_ERROR_UNKNOWN_PARAMETER , 10007 ) \
 X( int , GRB_ERROR_VALUE_OUT_OF_RANGE , 10008 ) \
 X( int , GRB_ERROR_NO_LICENSE , 10009 ) \
 X( int , GRB_ERROR_SIZE_LIMIT_EXCEEDED , 10010 ) \
 X( int , GRB_ERROR_CALLBACK , 10011 ) \
 X( int , GRB_ERROR_FILE_READ , 10012 ) \
 X( int , GRB_ERROR_FILE_WRITE , 10013 ) \
 X( int , GRB_ERROR_NUMERIC , 10014 ) \
 X( int , GRB_ERROR_IIS_NOT_INFEASIBLE , 10015 ) \
 X( int , GRB_ERROR_NOT_FOR_MIP , 10016 ) \
 X( int , GRB_ERROR_OPTIMIZATION_IN_PROGRESS , 10017 ) \
 X( int , GRB_ERROR_DUPLICATES , 10018 ) \
 X( int , GRB_ERROR_NODEFILE , 10019 ) \
 X( int , GRB_ERROR_Q_NOT_PSD , 10020 ) \
 X( int , GRB_ERROR_QCP_EQUALITY_CONSTRAINT , 10021 ) \
 X( int , GRB_ERROR_NETWORK , 10022 ) \
 X( int , GRB_ERROR_JOB_REJECTED , 10023 ) \
 X( int , GRB_ERROR_NOT_SUPPORTED , 10024 ) \
 X( int , GRB_ERROR_EXCEED_2B_NONZEROS , 10025 ) \
 X( int , GRB_ERROR_INVALID_PIECEWISE_OBJ , 10026 ) \
 X( int , GRB_ERROR_UPDATEMODE_CHANGE , 10027 ) \
 X( int , GRB_ERROR_CLOUD , 10028 ) \
 X( int , GRB_ERROR_MODEL_MODIFICATION , 10029 ) \
 X( int , GRB_ERROR_CSWORKER , 10030 ) \
 X( int , GRB_ERROR_TUNE_MODEL_TYPES , 10031 ) \
 X( int , GRB_ERROR_SECURITY , 10032 ) \
 X( int , GRB_CB_POLLING , 0 ) \
 X( int , GRB_CB_PRESOLVE , 1 ) \
 X( int , GRB_CB_SIMPLEX , 2 ) \
 X( int , GRB_CB_MIP , 3 ) \
 X( int , GRB_CB_MIPSOL , 4 ) \
 X( int , GRB_CB_MIPNODE , 5 ) \
 X( int , GRB_CB_MESSAGE , 6 ) \
 X( int , GRB_CB_BARRIER , 7 ) \
 X( int , GRB_CB_MULTIOBJ , 8 ) \
 X( int , GRB_CB_SPX_OBJVAL , 2001 ) \
 X( int , GRB_CB_SPX_PRIMINF , 2002 ) \
 X( int , GRB_CB_MIP_OBJBST , 3000 ) \
 X( int , GRB_CB_MIP_OBJBND , 3001 ) \
 X( int , GRB_CB_MIP_NODCNT , 3002 ) \
 X( int , GRB_CB_MIP_SOLCNT , 3003 ) \
 X( int , GRB_CB_MIP_NODLFT , 3005 ) \
 X( int , GRB_CB_MIPSOL_SOL , 4001 ) \
 X( int , GRB_CB_MIPSOL_OBJ , 4002 ) \
 X( int , GRB_CB_MIPSOL_OBJBST , 4003 ) \
 X( int , GRB_CB_MIPSOL_OBJBND , 4004 ) \
 X( int , GRB_CB_MIPSOL_NODCNT , 4005 ) \
 X( int , GRB_CB_MIPNODE_STATUS , 5001 ) \
 X( int , GRB_CB_MIPNODE_REL , 5002 ) \
 X( int , GRB_CB_MIPNODE_OBJBST , 5003 ) \
 X( int , GRB_CB_MIPNODE_OBJBND , 5004 ) \
 X( int , GRB_CB_MIPNODE_NODCNT , 5005 ) \
 X( int , GRB_CB_MIPNODE_SOLCNT , 5006 ) \
 X( int , GRB_MINIMIZE , 1 ) \
 X( int , GRB_MAXIMIZE , -1 ) \
 X( int , GRB_BASIC , 0 ) \
 X( int , GRB_NONBASIC_LOWER , -1 ) \
 X( int , GRB_NONBASIC_UPPER , -2 ) \
 X( int , GRB_SUPERBASIC , -3 ) \
 X( int , GRB_METHOD_AUTO , -1 ) \
 X( int , GRB_METHOD_PRIMAL , 0 ) \
 X( int , GRB_METHOD_DUAL , 1 ) \
 X( int , GRB_METHOD_BARRIER , 2 ) \
 X( int , GRB_MAX_STRLEN , 512 ) \
 X( char , GRB_LESS_EQUAL , '<' ) \
 X( char , GRB_GREATER_EQUAL , '>' ) \
 X( char , GRB_EQUAL , '=' ) \
 X( char , GRB_CONTINUOUS , 'C' ) \
 X( char , GRB_BINARY , 'B' ) \
 X( char , GRB_INTEGER , 'I' ) \
 X( double , GRB_INFINITY , 1e100 ) \
 X( const char * , GRB_CHAR_ATTR_SENSE , "Sense" ) \
 X( const char * , GRB_CHAR_ATTR_VTYPE , "VType" ) \
 X( const char * , GRB_DBL_ATTR_FARKASDUAL , "FarkasDual" ) \
 X( const char * , GRB_DBL_ATTR_FARKASPROOF , "FarkasProof" ) \
 X( const char * , GRB_DBL_ATTR_ITERCOUNT , "IterCount" ) \
 X( const char * , GRB_DBL_ATTR_LB , "LB" ) \
 X( const char * , GRB_DBL_ATTR_MAX_BOUND , "MaxBound" ) \
 X( const char * , GRB_DBL_ATTR_MAX_RHS , "MaxRHS" ) \
 X( const char * , GRB_DBL_ATTR_MAX_VIO , "MaxVio" ) \
 X( const char * , GRB_DBL_ATTR_NODECOUNT , "NodeCount" ) \
 X( const char * , GRB_DBL_ATTR_OBJ , "Obj" ) \
 X( const char * , GRB_DBL_ATTR_OBJBOUND , "ObjBound" ) \
 X( const char * , GRB_DBL_ATTR_OBJVAL , "ObjVal" ) \
 X( const char * , GRB_DBL_ATTR_OPENNODECOUNT , "OpenNodeCount" ) \
 X( const char * , GRB_DBL_ATTR_PI , "Pi" ) \
 X( const char * , GRB_DBL_ATTR_QCPI , "QCPi" ) \
 X( const char * , GRB_DBL_ATTR_RC , "RC" ) \
 X( const char * , GRB_DBL_ATTR_RHS , "RHS" ) \
 X( const char * , GRB_DBL_ATTR_RUNTIME , "Runtime" ) \
 X( const char * , GRB_DBL_ATTR_SLACK , "Slack" ) \
 X( const char * , GRB_DBL_ATTR_START , "Start" ) \
 X( const char * , GRB_DBL_ATTR_UB , "UB" ) \
 X( const char * , GRB_DBL_ATTR_UNBDRAY , "UnbdRay" ) \
 X( const char * , GRB_DBL_ATTR_X , "X" ) \
 X( const char * , GRB_INT_ATTR_BARITERCOUNT , "BarIterCount" ) \
 X( const char * , GRB_INT_ATTR_CBASIS , "CBasis" ) \
 X( const char * , GRB_INT_ATTR_IS_MIP , "IsMIP" ) \
 X( const char * , GRB_INT_ATTR_IS_QCP , "IsQCP" ) \
 X( const char * , GRB_INT_ATTR_IS_QP , "IsQP" ) \
 X( const char * , GRB_INT_ATTR_MODELSENSE , "ModelSense" ) \
 X( const char * , GRB_INT_ATTR_NUMBINVARS , "NumBinVars" ) \
 X( const char * , GRB_INT_ATTR_NUMCONSTRS , "NumConstrs" ) \
 X( const char * , GRB_INT_ATTR_NUMGENCONSTRS , "NumGenConstrs" ) \
 X( const char * , GRB_INT_ATTR_NUMINTVARS , "NumIntVars" ) \
 X( const char * , GRB_INT_ATTR_NUMQCONSTRS , "NumQConstrs" ) \
 X( const char * , GRB_INT_ATTR_NUMQNZS , "NumQNZs" ) \
 X( const char * , GRB_INT_ATTR_NUMSOS , "NumSOS" ) \
 X( const char * , GRB_INT_ATTR_NUMSTART , "NumStart" ) \
 X( const char * , GRB_INT_ATTR_NUMVARS , "NumVars" ) \
 X( const char * , GRB_INT_ATTR_SOLCOUNT , "SolCount" ) \
 X( const char * , GRB_INT_ATTR_STATUS , "Status" ) \
 X( const char * , GRB_INT_ATTR_VBASIS , "VBasis" ) \
 X( const char * , GRB_STR_ATTR_MODELNAME , "ModelName" ) \
 X( const char * , GRB_DBL_PAR_CUTOFF , "Cutoff" ) \
 X( const char * , GRB_DBL_PAR_FEASIBILITYTOL , "FeasibilityTol" ) \
 X( const char * , GRB_DBL_PAR_INTFEASTOL , "IntFeasTol" ) \
 X( const char * , GRB_DBL_PAR_ITERATIONLIMIT , "IterationLimit" ) \
 X( const char * , GRB_DBL_PAR_MIPGAP , "MIPGap" ) \
 X( const char * , GRB_DBL_PAR_MIPGAPABS , "MIPGapAbs" ) \
 X( const char * , GRB_DBL_PAR_NODELIMIT , "NodeLimit" ) \
 X( const char * , GRB_DBL_PAR_OBJSCALE , "ObjScale" ) \
 X( const char * , GRB_DBL_PAR_OPTIMALITYTOL , "OptimalityTol" ) \
 X( const char * , GRB_DBL_PAR_POOLGAP , "PoolGap" ) \
 X( const char * , GRB_DBL_PAR_POOLGAPABS , "PoolGapAbs" ) \
 X( const char * , GRB_DBL_PAR_TIMELIMIT , "TimeLimit" ) \
 X( const char * , GRB_INT_PAR_DUALREDUCTIONS , "DualReductions" ) \
 X( const char * , GRB_INT_PAR_INFUNBDINFO , "InfUnbdInfo" ) \
 X( const char * , GRB_INT_PAR_LAZYCONSTRAINTS , "LazyConstraints" ) \
 X( const char * , GRB_INT_PAR_LOGTOCONSOLE , "LogToConsole" ) \
 X( const char * , GRB_INT_PAR_METHOD , "Method" ) \
 X( const char * , GRB_INT_PAR_NONCONVEX , "NonConvex" ) \
 X( const char * , GRB_INT_PAR_NUMERICFOCUS , "NumericFocus" ) \
 X( const char * , GRB_INT_PAR_OUTPUTFLAG , "OutputFlag" ) \
 X( const char * , GRB_INT_PAR_PRECRUSH , "PreCrush" ) \
 X( const char * , GRB_INT_PAR_PRESOLVE , "Presolve" ) \
 X( const char * , GRB_INT_PAR_QCPDUAL , "QCPDual" ) \
 X( const char * , GRB_INT_PAR_SOLUTIONLIMIT , "SolutionLimit" ) \
 X( const char * , GRB_INT_PAR_STARTNUMBER , "StartNumber" ) \
 X( const char * , GRB_INT_PAR_THREADS , "Threads" ) \
 X( const char * , GRB_STR_PAR_LOGFILE , "LogFile" )

/*--------------------------------------------------------------------------*/
/*------------------------------- THE API ----------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef GRB_API_LISTS_ONLY

#if MILPSolver_GUROBI_RUNTIME

/* the opaque types of Gurobi, declared as its header does */
typedef struct _GRBenv GRBenv;
typedef struct _GRBmodel GRBmodel;

/* the sparse vector of GRBFSolve(), as the header of Gurobi has it */
typedef struct SVector {
 int len;
 int * ind;
 double * val;
 } GRBsvec;

namespace SMSpp_di_unipi_it::GRBMILPSolverAPI {

#define GRB_API_POINTER( type , name , args ) extern type ( * name ) args;
 GRB_API_FUNCTIONS( GRB_API_POINTER )
 GRB_API_MACRO_FUNCTIONS( GRB_API_POINTER )
#undef GRB_API_POINTER

#define GRB_API_CONSTANT( type , name , value ) \
 inline constexpr type name = value;
 GRB_API_CONSTANTS( GRB_API_CONSTANT )
#undef GRB_API_CONSTANT

/*--------------------------------------------------------------------------*/
/// opens the library of Gurobi and sets the functions, the first time
/** The library is the first that is found, among those of the versions
 * of Gurobi from the most recent to the oldest one that GRBMILPSolver
 * supports [see GRBMILPSolverAPI.cpp], of
 *
 * - the file in the environment variable SMSpp_GUROBI_LIBRARY, if any;
 *
 * - the directories lib and bin of GUROBI_HOME, the directory of the
 *   platform, e.g., /opt/gurobi1300/linux64, as Gurobi says;
 *
 * - those of the platform in GUROBI_ROOT, the directory that holds it,
 *   e.g., /opt/gurobi, as the find module of Gurobi and the installer of
 *   MILPSolver say;
 *
 * - the directories lib and Library/bin of CONDA_PREFIX, where the
 *   package gurobi of conda puts it;
 *
 * - those in which the system looks for the libraries of a program;
 *
 * - those in which the installers of Gurobi put it, and the gurobi* of
 *   HOME (or USERPROFILE), where the installer of MILPSolver puts it when
 *   it cannot write in the system.
 *
 * Returns true if all the functions are there and the version is one that
 * GRBMILPSolver supports, otherwise false with what went wrong in error.
 * Called under the lock of the environment of GRBMILPSolver. */

bool load( std::string & error );

}  // end( namespace SMSpp_di_unipi_it::GRBMILPSolverAPI )

#else

#include <gurobi_c.h>

namespace SMSpp_di_unipi_it::GRBMILPSolverAPI {

/// the library is linked, so there is nothing to open
inline bool load( std::string & ) { return( true ); }

}  // end( namespace SMSpp_di_unipi_it::GRBMILPSolverAPI )

#endif

#endif  // GRB_API_LISTS_ONLY

/*--------------------------------------------------------------------------*/

#endif  /* GRBMILPSolverAPI.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File GRBMILPSolverAPI.h -----------------------*/
/*--------------------------------------------------------------------------*/
