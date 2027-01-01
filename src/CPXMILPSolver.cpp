/*--------------------------------------------------------------------------*/
/*------------------------- File CPXMILPSolver.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the CPXMILPSolver class.
 *
 * \author Enrico Calandrini \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Niccolo' Iardella \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Kostas Tavlaridis-Gyparakis \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Enrico Calandrini, Antonio Frangioni,
 *                      Niccolo' Iardella, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------- MACROS -----------------------------------*/
/*--------------------------------------------------------------------------*/
/* If the macro CPXMILPSOLVER_CHECK is given a nonzero value (either by it
 * being externally defined or by changing the definition below), then
 * CPXcheckcopylp() is invoked on the data structure prior to passing the
 * problem to Cplex. Note, however, that
 *
 *  THIS REQUIRES check.c FROM THE CPLEX DISTRIBUTION, USUALLY TO BE FOUND
 *  SOMEWHERE LIKE <cplex root>/cplex/examples/src/c, TO BE SOMEWHERE THAT
 *  CAN BE FOUND BY AN #include DIRECTIVE IN THIS FILE, WHICH IS USUALLY NOT
 *
 * The simple solution is just to temporarily copy check.c from (wherever
 * it is) to MILPSolver/include. */

#ifndef CPXMILPSOLVER_CHECK
 #define CPXMILPSOLVER_CHECK 0
#endif

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstring>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <algorithm>
#include <queue>
#include <utility>

#include <LinearFunction.h>

#include <QuadFunction.h>

#include "CPXMILPSolver.h"

#include "CPXMILPSolverAPI.h"

#if CPXMILPSOLVER_CHECK
 #include "check.c"
#endif

#ifdef MILPSOLVER_DEBUG
 #define DEBUG_LOG( stuff ) std::cout << "[MILPSolver DEBUG] " << stuff
#else
 #define DEBUG_LOG( stuff )
#endif

// include the proper CPLEX parameter mapping
#include <boost/preprocessor/cat.hpp>
#include <boost/preprocessor/stringize.hpp>
#include BOOST_PP_STRINGIZE( BOOST_PP_CAT( CPXMILPSolver_PARS , _maps.h ) )

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

// the functions and the constants of CPLEX [see CPXMILPSolverAPI.h]
using namespace SMSpp_di_unipi_it::CPXMILPSolverAPI;

/*--------------------------------------------------------------------------*/
/*-------------------------- FACTORY MANAGEMENT ----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( CPXMILPSolver );

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::static_initialization( void )
{
 SMSpp_set_usable( "CPXMILPSolver" , [] {
   // the library is there and an environment opens, the license being
   // checked there, once for the process
   static const bool usable = [] {
     if( std::string error ; ! CPXMILPSolverAPI::load( error ) )
      return( false );
     int status = 0;
     auto e = CPXopenCPLEX( & status );
     if( ! e )
      return( false );
     CPXcloseCPLEX( & e );
     return( true );
     }();
   return( usable );
   } );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- FUNCTIONS ----------------------------------*/
/*--------------------------------------------------------------------------*/

// the value of a bound or of a side of a row as CPLEX takes it: an infinite
// one is CPX_INFBOUND

static inline double cpx_bound( double b )
{
 if( b == Inf< double >() )
  return( CPX_INFBOUND );
 if( b == -Inf< double >() )
  return( -CPX_INFBOUND );
 return( b );
 }

/*--------------------------------------------------------------------------*/
// true if the version of CPLEX has the parameter, otherwise false with a
// warning: the parameters of CPXMILPSolver may be those of a more recent
// version than the one of the library [see CPXMILPSolver_PARS]

static bool has_par( CPXCENVptr env , int id )
{
 int type;
 if( ! CPXgetparamtype( env , id , & type ) )
  return( true );

 std::cerr << "CPXMILPSolver::set_par: warning: this version of CPLEX has "
              "no parameter " << id << ", which is ignored" << std::endl;
 return( false );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver_callback( CPXCALLBACKCONTEXTptr context ,
			    CPXLONG contextid , void * userhandle )
{
 // just defer to the class method
 return( static_cast< CPXMILPSolver * >( userhandle
					 )->callback( context , contextid ) );
 }

thread_local CPXMILPSolver::CallbackFrame CPXMILPSolver::f_cb_frame;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

CPXMILPSolver::CPXMILPSolver( void ) :
 MILPRelaxationSolver() , env( nullptr ) , lp( nullptr ) ,
 f_callback_set( false ) ,
 UpCutOff( Inf< double >() ) , LwCutOff( -Inf< double >() )
{
 // the library of CPLEX, where it is opened and not linked
 if( std::string error ; ! CPXMILPSolverAPI::load( error ) )
  throw( std::runtime_error( "CPXMILPSolver::CPXMILPSolver: " + error ) );

 int status = 0;
 env = CPXopenCPLEX( & status );
 if( ! env )
  throw( std::runtime_error(
             "CPXMILPSolver::CPXMILPSolver: "
             "CPXopenCPLEX returned with status " +
             std::to_string( status ) ) );
 lp = nullptr;
 #ifdef MILPSolver_DEBUG
  CPXsetintparam( env , CPXPARAM_Read_DataCheck , CPX_DATACHECK_WARN );
 #endif
 }

/*--------------------------------------------------------------------------*/

CPXMILPSolver::~CPXMILPSolver()
{
 for( auto el : v_ConfigDB )
  delete el;

 if( lp )
  CPXfreeprob( env , & lp );

 CPXcloseCPLEX( & env );

 cpx_quad_var_aux.clear();
 cpx_quad_con_aux.clear();
 cpx_free_aux.clear();
 }

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void CPXMILPSolver::clear_problem( unsigned int what )
{
 MILPSolver::clear_problem( 0 );

 if( lp ) {
  CPXfreeprob( env , & lp );
  lp = nullptr;
  }

 f_kept = KeptSolution();
 f_cstat.clear();
 f_rstat.clear();
 f_farkas_status = -1;
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::load_problem( void )
{
 MILPSolver::load_problem();

 int status = 0;

 cpx_quad_var_aux.clear();
 cpx_quad_con_aux.clear();
 cpx_qrows_nolin.clear();
 cpx_free_aux.clear();
 f_farkas_status = -1;

 if( lp )
  CPXfreeprob( env , & lp );
 lp = CPXcreateprob( env , & status , prob_name.c_str() );
 f_kept = KeptSolution();
 f_cstat.clear();
 f_rstat.clear();

 std::vector< double > cpx_lb = lb;
 std::vector< double > cpx_ub = ub;
 std::vector< double > cpx_rhs = rhs;

 for( int i = 0 ; i < numcols ; ++i ) {
  if( cpx_lb[ i ] == -Inf< double >() )
   cpx_lb[ i ] = -CPX_INFBOUND;
  if( cpx_ub[ i ] == Inf< double >() )
   cpx_ub[ i ] = CPX_INFBOUND;
  }

 for( int i = 0 ; i < numrows ; ++i ) {
  if( cpx_rhs[ i ] == -Inf< double >() )
   cpx_rhs[ i ] = -CPX_INFBOUND;
  if( cpx_rhs[ i ] == Inf< double >() )
    cpx_rhs[ i ] = CPX_INFBOUND;
  }
 
 // Separable quadratic problem
 bool is_sqp = std::any_of( q_objective.begin() ,
                           q_objective.end() ,
                           []( double d ) { return( d != 0 ); } );

 // General quadratic problem
 bool is_qp = std::any_of( ndq_objective.begin() ,
                           ndq_objective.end() ,
                           []( double d ) { return( d != 0 ); } );

 // Quadratic constrained problem
 bool is_qcp = ( numquadrows > 0 );

 if( ! is_qcp ) {
  // In the LP configuration we can simply add all the linear constraints
  // together.
  #if CPXMILPSOLVER_CHECK
    status = CPXcheckcopylp( env , lp , numcols , numrows , objsense ,
			   objective.data() , cpx_rhs.data() , sense.data() ,
			   matbeg.data() , matcnt.data() , matind.data() ,
			   matval.data() , cpx_lb.data() , cpx_ub.data() ,
			   rngval.data() );
    if( ! status )
      std::cerr << "CPXcheckcopylp() returned nonzero status" << std::endl;
 #endif
 
 if( use_custom_names )
  CPXcopylpwnames( env , lp , numcols , numrows , objsense ,
                   objective.data(), cpx_rhs.data() , sense.data() ,
                   matbeg.data() , matcnt.data() , matind.data() ,
                   matval.data() , cpx_lb.data() , cpx_ub.data() ,
                   rngval.data() , colname.data() , rowname.data() );
 else
  CPXcopylp( env , lp , numcols , numrows , objsense ,
             objective.data() , cpx_rhs.data() , sense.data() ,
             matbeg.data() , matcnt.data() , matind.data() ,
             matval.data() , cpx_lb.data() , cpx_ub.data() ,
             rngval.data() );

 // adding ctype information automatically changes the problem type
 // from continuous to mixed integer
 if( int_vars > 0 )
  CPXcopyctype( env , lp , xctype.data() );
 }
 else {
  // In QCP models we add one constraint at time.

  // Initialize vector mapping quadratic rows into auxiliary variables and
  // constraints with length equal to the number of rows (used when
  // cons_modification = true).
  cpx_quad_var_aux.resize( numrows , -1 );
  cpx_quad_con_aux.resize( numrows , -1 );

  // Initialize vector containing all the indices of quadratic constraints.
  // (used when cons_modification = false).

  // Firstly add variables with objective coefficients
  if( use_custom_names ) {
    if( int_vars > 0 )
      CPXnewcols( env , lp , numcols , objective.data() , cpx_lb.data() , 
             cpx_ub.data() , xctype.data() , colname.data() );
    else
      // adding ctype information automatically changes the problem type
      // from continuous to mixed integer
      CPXnewcols( env , lp , numcols , objective.data() , cpx_lb.data() , 
             cpx_ub.data() , nullptr , colname.data() );
  }
  else {
    if( int_vars > 0 )
      CPXnewcols( env , lp , numcols , objective.data() , cpx_lb.data() , 
             cpx_ub.data() , xctype.data() , nullptr );
    else
      // adding ctype information automatically changes the problem type
      // from continuous to mixed integer
      CPXnewcols( env , lp , numcols , objective.data() , cpx_lb.data() , 
             cpx_ub.data() , nullptr , nullptr );
  }
  
  // Now add all constraints
  int count_quad = 0; // Counter of already inserted quadratic constraint
  int num_qauxvar = 0; // Counter of already inserted auxiliary variables
  for( int i = 0 ; i < numrows ; i++ ) {
    // retrieve constraint name
    char * name = use_custom_names ? rowname[ i ] : NULL;
    
    //if( q_part[ i ].nonZeros() == 0 ) {
    if( q_part[ i ].empty() ) {
      // Simple Linear Constraint
      int nzcnt = matcnt[ i ];
      int start = matbeg[ i ];

      std::array< int , 2 > rmatbeg = { 0 , nzcnt };
      std::vector< int > rmatind;
      rmatind.reserve( nzcnt );
      std::vector< double > rmatval;
      rmatval.reserve( nzcnt );

      // get the coefficients to fill the matrix
      for( int j = 0 ; j < nzcnt ; j++ ) {
        rmatind.push_back( matind[ start + j ] );
        rmatval.push_back( matval[ start + j ] );
      }
      
      // update the CPLEX problem
      CPXaddrows( env , lp , 0 , 1 , rmatind.size() , & cpx_rhs[ i ] , 
                  & sense[ i ] , rmatbeg.data() , rmatind.data() , 
                  rmatval.data() , nullptr , &name );

      if( sense[ i ] == 'R' ) {
        // the index of the linear row in CPLEX, which has none for the
        // quadratic rows with no linear part met so far
        int linear_idx = i - int( cpx_qrows_nolin.size() );
        CPXchgrngval( env , lp , 1 , & linear_idx , & rngval[ i ] );
      }
     }
    else {
      // Quadratic Constraint
      /* In CPXMILPSolver we handle quadratic constraints like 
       * q x + x^T Q x <= q_0 by considering different scenarios:
       *  - if q is null, then we simply add the constraint x^T Q x <= q_0
       *
       *  - otherwise, we build two separate constraint: q x + v <= q_0 
       *    and v >= x^T Q x, with v being an auxiliary variable. This is 
       *    because CPLEX does not allow to directly modify quadratic 
       *    constraints. */
      
      // Retrieve number of nonzeros in the linear part of the constraint
      int nzcnt = matcnt[ i ];

      if( nzcnt == 0 ) {
        // Case where q is null
        
        // Prepare coefficients for quadratic part
        std::vector< int > qidx1;
        std::vector< int > qidx2;
        std::vector< double > qcoeff;

        // Call specific function to generate the structures required
        generate_qcon_matrix( qidx1 , qidx2 , qcoeff , i , true);

        // we can directly add the quadratic constraint
        cpx_add_qconstr( i , -1 , sense[ i ] , cpx_rhs[ i ] , qidx1 , qidx2 ,
                         qcoeff , name );

        // a row that has no linear row in CPLEX
        cpx_qrows_nolin.push_back( i );
      }
      else{
        // Case where q is not null

        // Retrieve q
        int start = matbeg[ i ];
        std::array< int , 2 > rmatbeg = { 0 , nzcnt };
        std::vector< int > rmatind;
        rmatind.reserve( nzcnt );
        std::vector< double > rmatval;
        rmatval.reserve( nzcnt );

        // get the coefficients to fill the matrix
        for( int j = 0 ; j < nzcnt ; j++ ) {
          rmatind.push_back( matind[ start + j ] );
          rmatval.push_back( matval[ start + j ] );
        }

        // Prepare coefficients for quadratic part
        std::vector< int > qidx1;
        std::vector< int > qidx2;
        std::vector< double > qcoeff;
        char sense_q;
        
        if( sense[ i ] == 'L' )
          sense_q = 'G';
        else if( sense[ i ] == 'G' )
          sense_q = 'L';
        else
          sense_q = 'E';

        // Call specific function to generate the structures required
        generate_qcon_matrix( qidx1 , qidx2 , qcoeff , i , false );

        // the auxiliary variable v is the reserved column of the row [see
        // reserved_slots()], free, with coefficient 1 in the row
        const int aux = first_reserved_col() + cpx_aux_col0 + count_quad;
        const char lu[] = { 'L' , 'U' };
        const int ix[] = { aux , aux };
        const double bd[] = { -CPX_INFBOUND , CPX_INFBOUND };
        CPXchgbds( env , lp , 2 , ix , lu , bd );

        rmatind.push_back( aux );
        rmatval.push_back( 1 );

        // update the CPLEX problem with q x + v <= q_0
        CPXaddrows( env , lp , 0 , 1 , rmatind.size() , & cpx_rhs[ i ] , 
                  & sense[ i ] , rmatbeg.data() , rmatind.data() , 
                  rmatval.data() , nullptr , &name );

        // Now we have to create the auxiliary quadratic constraint
        std::string tmp_con = "quad_aux_con_" + std::to_string( num_qauxvar );

        cpx_add_qconstr( i , aux , sense_q , 0 , qidx1 , qidx2 , qcoeff ,
                         tmp_con.c_str() );

        cpx_quad_var_aux[ i ] = aux;  // index of the auxiliary variable
        num_qauxvar++; // Update counter of auxiliary variables
       }
      cpx_quad_con_aux[ i ] = count_quad; // Index of quad con
      ++count_quad;
      }
    }

  // the reserved columns that are the v of no row, free for the quadratic
  // rows to come, the first one last
  const int aux0 = first_reserved_col() + cpx_aux_col0;
  std::vector< bool > used( cpx_aux_cols , false );
  for( auto aux : cpx_quad_var_aux )
   if( aux != -1 )
    used[ aux - aux0 ] = true;
  for( int k = cpx_aux_cols ; k-- > 0 ; )
   if( ! used[ k ] )
    cpx_free_aux.push_back( aux0 + k );
  }

 // Add objective quadratic terms
 if( is_sqp || is_qp ) {
  if( numnnzq == 0 ) {
    /* All the off diagonal terms in the quadratic objective matrix
    * are zero. Thus, the QP is separable. */

    // CPLEX evaluates the corresponding objective with a factor
    // of 0.5 in front of the quadratic objective term.
    std::vector< double > double_q_obj = q_objective;
    for( auto & qi : double_q_obj )
    qi *= 2;

    // adding q_objective information automatically changes the problem type
    // from linear to quadratic
    CPXcopyqpsep( env , lp , double_q_obj.data() );
  }
  else {
    /* We have a non-separable Quadratic Problem. CPLEX require you
    * to specify the entire Q matrix.
    *
    * #qmatbeg, #qmatcnt, #qmatind and #qmatval define the (sparse) quadratic
    * objective matrix by its nonzero coefficients. These are grouped by column
    * in the array matval. The nonzero elements of every column must be stored
    * in sequential locations in this array with qmatbeg[ j ] containing the
    * index of the beginning of column j and qmatcnt[ j ] containing the number
    * of entries in column j. The components of qmatbeg must be in ascending
    * order. For each k, qmatind[ k ] specifies the row number of the
    * corresponding coefficient, qmatval[ k ]. 
    * NOTE: Q must be symmetric when copied to CPLEX. */
    std::vector< int > qmatbeg;     ///< Beginnings of q objective matrix
                                    ///< columns
    std::vector< int > qmatcnt;     ///< Sizes of q objective matrix columns
    std::vector< int > qmatind;     ///< Indices of rows for each coefficient
    std::vector< double > qmatval;  ///< All nonzero coefficients

    // Call specific function to generate the structures required
    generate_qobj_matrix( qmatbeg , qmatcnt , qmatind, qmatval );

    // adding q_objective information automatically changes the problem type
    // from linear to quadratic
    CPXcopyquad( env , lp , qmatbeg.data() , qmatcnt.data() , 
                    qmatind.data() , qmatval.data() );
   }
  }

 // the base representation isn't needed anymore
 MILPSolver::clear_problem( 15 );

 }  // end( CPXMILPSolver::load_problem )

/*--------------------------------------------------------------------------*/

double CPXMILPSolver::get_problem_lb( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_lb( var );
 if( b == -Inf< double >() )
  b = -CPX_INFBOUND;

 return( b );
 }

/*--------------------------------------------------------------------------*/

double CPXMILPSolver::get_problem_ub( const ColVariable & var ) const
{
 double b = MILPSolver::get_problem_ub( var );
 if( b == Inf< double >() )
  b = CPX_INFBOUND;

 return( b );
 }

/*--------------------------------------------------------------------------*/

std::array< double , 2 > CPXMILPSolver::get_problem_bounds(
					      const ColVariable & var ) const
{
 auto ret = MILPSolver::get_problem_bounds( var );
 if( ret[ 0 ] == -Inf< double >() )
  ret[ 0 ] = -CPX_INFBOUND;
 if( ret[ 1 ] == Inf< double >() )
  ret[ 1 ] = CPX_INFBOUND;
 return( ret );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::guts_of_compute( void )
{
 // Note: locking, process_modifications() and the LP cut separation loop
 // (when intRelaxIntVars == 2) are all handled by MILPSolver::compute().
 // This method is only responsible for the actual CPLEX call.

 // what free_workspace() kept is the solution of the previous solve, and
 // so is the Farkas certificate read last
 f_kept.valid = false;
 f_farkas_status = -1;
 f_cert.ready = false;
 f_cert_answer = 0;  // the results are those of CPLEX

 // the next solution is the incumbent of this solve, then those of its pool
 f_pool_sol = -1;
 f_pool_order.clear();
 f_pool_vals.clear();
 f_pool_next = -1;

 // if required, write the problem to file- - - - - - - - - - - - - - - - - -
 if( ! output_file.empty() )
  CPXwriteprob( env , lp , output_file.c_str() , NULL );

 // figure out which API function is to be called - - - - - - - - - - - - - -
 bool is_qp = false;
 switch( CPXgetprobtype( env , lp ) ) {
  case( CPXPROB_LP ):
   // DEBUG_LOG( "CPLEX problem type: LP" << std::endl );
   // break;
  case( CPXPROB_MILP ):
   // DEBUG_LOG( "CPLEX problem type: MILP" << std::endl );
   break;
  case( CPXPROB_FIXEDMILP ):
   // DEBUG_LOG( "CPLEX problem type: FIXEDMILP" << std::endl );
   break;
  case( CPXPROB_QP ):
   // DEBUG_LOG( "CPLEX problem type: QP" << std::endl );
   // is_qp = true;
   // break;
  case( CPXPROB_MIQP ):
   // DEBUG_LOG( "CPLEX problem type: MIQP" << std::endl );
   // is_qp = true;
   // break;
  case( CPXPROB_FIXEDMIQP ):
   // DEBUG_LOG( "CPLEX problem type: FIXEDMIQP" << std::endl );
   //is_qp = true;
   //break;
  case( CPXPROB_QCP ):
   // DEBUG_LOG( "CPLEX problem type: QCP" << std::endl );
   //throw( std::runtime_error( "Unsupported CPLEX problem type" ) );
  case( CPXPROB_MIQCP ):
   // DEBUG_LOG( "CPLEX problem type: MIQCP" << std::endl );
   //throw( std::runtime_error( "Unsupported CPLEX problem type" ) );
   is_qp = true;
   break;
  default:
   throw( std::runtime_error(
              "CPXMILPSolver::guts_of_compute: "
              "undefined CPLEX problem type" ) );
  }

 // the actual call to CPLEX- - - - - - - - - - - - - - - - - - - - - - - - -
 CPXgettime( env , & starting_time ); // store initial timestamp

 // dispatch LP vs MIP: the MIP path is taken only if the model has integer
 // columns, i.e., with intRelaxIntVars == 0; with 1 or 2 the integer
 // Variable are loaded as continuous ones, int_vars is 0, and the LP (or
 // QP) path is taken, where no callback is installed; with 2 it is
 // MILPSolver::compute() that runs the cut separation loop around this
 // method
 if( ( int_vars > 0 ) && ( relax_int_vars != 2 ) ) {  // the MIP case- - - - -

  if( ( CutSepPar & 7 ) ||
      ( UpCutOff < Inf< double >() ) || ( LwCutOff > - Inf< double >() ) ) {
   // the callback has to be set
   CPXLONG cntxt = 0;
   if( ( UpCutOff < Inf< double >() ) || ( LwCutOff > - Inf< double >() ) )
    cntxt = CPX_CALLBACKCONTEXT_LOCAL_PROGRESS
          | CPX_CALLBACKCONTEXT_GLOBAL_PROGRESS;
   if( CutSepPar & 3 )
    cntxt |= CPX_CALLBACKCONTEXT_RELAXATION;
   if( CutSepPar & 4 )
    cntxt |= CPX_CALLBACKCONTEXT_CANDIDATE;

   CPXcallbacksetfunc( env , lp , cntxt , & CPXMILPSolver_callback , this );
   f_callback_set = true;
   }
  else
   if( f_callback_set ) {    // the callback was set
    CPXcallbacksetfunc( env , lp , 0 , nullptr , nullptr );  // un-set it
    f_callback_set = false;
    }

  int status = timed( ePhaseSolve , [ this ] {
	return( solve_or_one_thread( [ this ] {
				      return( CPXmipopt( env , lp ) ); } ) );
	} );

  // an exception of the callback, kept there, is thrown again here
  if( f_cb_failed.exchange( false ) )
   std::rethrow_exception( std::exchange( f_cb_exception , nullptr ) );

  if( status ) {
   if( status == CPXERR_SUBPROB_SOLVE )
    sol_status = decode_lqp_status( CPXgetsubstat( env , lp ) );
   else
    sol_status = decode_cpx_error( status );

   return( sol_status );
   }

  sol_status = decode_mip_status( sol_stat() );
  return( sol_status );
  }

 // the continuous case - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // (no MIP callback is installed here even if CutSepPar > 0: when
 // relax_int_vars == 2 the LP separation loop is driven by MILPSolver
 // around this method)

 if( f_callback_set ) {    // a callback was set in a previous solve
  CPXcallbacksetfunc( env , lp , 0 , nullptr , nullptr );  // un-set it
  f_callback_set = false;
  }

 restore_basis();
 const bool lp_cutoff = set_lp_cutoff();
 const int status = timed( ePhaseSolve , [ & ] {
	return( solve_or_one_thread( [ & ] {
				      return( optimize_ipm_fallback( is_qp ) );
				      } ) ); } );
 if( lp_cutoff )
  reset_lp_cutoff();

 if( status ) {
  sol_status = decode_cpx_error( status );  // error
  return( sol_status );
  }

 // Respect the selected algorithm and propagate its status directly.
 // An infeasible primal level projection is an ordinary empty-level result.
 // The dual simplex stopped by the limit on its objective that
 // set_lp_cutoff() gives it has stopped at the cutoff of this Solver
 const int stat = sol_stat();
 if( lp_cutoff && ( ( stat == CPX_STAT_ABORT_OBJ_LIM ) ||
                    ( stat == CPX_STAT_ABORT_DUAL_OBJ_LIM ) ) )
  sol_status = kCutOff;
 else
  sol_status = decode_lqp_status( stat );

 // the simplex of a QP with ranged rows started from a basis may end at a
 // point it calls optimal that violates a ranged row by its range: such a
 // QP is solved again from no basis
 if( is_qp && ( sol_status == kOK ) && ( max_row_violation() > 1e-5 ) ) {
  int advance = 1;
  CPXgetintparam( env , CPXPARAM_Advance , & advance );
  CPXsetintparam( env , CPXPARAM_Advance , 0 );
  const int status2 = timed( ePhaseSolve , [ & ] {
	return( solve_or_one_thread( [ & ] {
				      return( optimize_ipm_fallback( is_qp ) );
				      } ) ); } );
  CPXsetintparam( env , CPXPARAM_Advance , advance );
  if( status2 ) {
   sol_status = decode_cpx_error( status2 );
   return( sol_status );
   }
  sol_status = decode_lqp_status( sol_stat() );
  }

 // what certify_bounds() starts from at the next compute()
 keep_basis();

 // with intFreeWorkspace, an LP optimal or stopped by the cutoff, whose
 // solution is all in x, pi and dj, does without the memory CPLEX keeps
 // after a solve until the next one
 if( free_ws &&
     ( ( stat == CPX_STAT_OPTIMAL ) || ( sol_status == kCutOff ) ) &&
     ( CPXgetprobtype( env , lp ) == CPXPROB_LP ) )
  free_workspace();

 return( sol_status );

 }  // end( CPXMILPSolver::guts_of_compute )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::keep_basis( void )
{
 f_cert.ready = false;
 if( ( certify_basis <= 0 ) || free_ws || ( sol_status != kOK ) ||
     ( numquadrows > 0 ) || ( CPXgetprobtype( env , lp ) != CPXPROB_LP ) ||
     ( CPXgetstat( env , lp ) != CPX_STAT_OPTIMAL ) )
  return;

 int method , type , pfeas , dfeas;
 if( CPXsolninfo( env , lp , & method , & type , & pfeas , & dfeas ) ||
     ( type != CPX_BASIC_SOLN ) || ( ! pfeas ) || ( ! dfeas ) )
  return;

 const int n = CPXgetnumcols( env , lp );
 const int r = CPXgetnumrows( env , lp );
 auto & c = f_cert;
 c.col_value.resize( n );
 c.col_dual.resize( n );
 c.col_lower.resize( n );
 c.col_upper.resize( n );
 c.col_cost.resize( n );
 c.col_status.resize( n );
 c.row_value.resize( r );
 c.row_dual.resize( r );
 c.row_lower.resize( r );
 c.row_upper.resize( r );
 c.row_status.resize( r );
 c.basic.resize( r );

 std::vector< int > cstat( n ) , rstat( r ) , head( r );
 std::vector< char > sns( r );
 std::vector< double > rhs( r ) , rng( r );
 if( ( n && ( CPXgetx( env , lp , c.col_value.data() , 0 , n - 1 ) ||
              CPXgetdj( env , lp , c.col_dual.data() , 0 , n - 1 ) ||
              CPXgetlb( env , lp , c.col_lower.data() , 0 , n - 1 ) ||
              CPXgetub( env , lp , c.col_upper.data() , 0 , n - 1 ) ||
              CPXgetobj( env , lp , c.col_cost.data() , 0 , n - 1 ) ) ) ||
     ( r && ( CPXgetpi( env , lp , c.row_dual.data() , 0 , r - 1 ) ||
              CPXgetax( env , lp , c.row_value.data() , 0 , r - 1 ) ||
              CPXgetrhs( env , lp , rhs.data() , 0 , r - 1 ) ||
              CPXgetsense( env , lp , sns.data() , 0 , r - 1 ) ||
              CPXgetrngval( env , lp , rng.data() , 0 , r - 1 ) ||
              CPXgetbhead( env , lp , head.data() , nullptr ) ) ) ||
     CPXgetbase( env , lp , n ? cstat.data() : nullptr ,
                 r ? rstat.data() : nullptr ) ||
     CPXgetobjval( env , lp , & c.obj ) )
  return;

 for( int j = 0 ; j < n ; ++j )
  switch( cstat[ j ] ) {
   case( CPX_BASIC ):      c.col_status[ j ] = BasisCert::kBasic; break;
   case( CPX_AT_LOWER ):   c.col_status[ j ] = BasisCert::kAtLower; break;
   case( CPX_AT_UPPER ):   c.col_status[ j ] = BasisCert::kAtUpper; break;
   case( CPX_FREE_SUPER ): c.col_status[ j ] = BasisCert::kFree; break;
   default:                c.col_status[ j ] = BasisCert::kOther;
   }

 // the rows by their activity, within the sides; a nonbasic row is at the
 // side closer to its activity, an equality one at the side that the sign
 // of its dual value gives
 const double sgn = ( CPXgetobjsen( env , lp ) == CPX_MIN ) ? 1 : -1;
 if( ! rows_sides( sns , rhs , rng , c.row_lower , c.row_upper ) )
  return;
 for( int i = 0 ; i < r ; ++i )
  if( rstat[ i ] == CPX_BASIC )
   c.row_status[ i ] = BasisCert::kBasic;
  else
   if( c.row_lower[ i ] == c.row_upper[ i ] )
    c.row_status[ i ] = ( sgn * c.row_dual[ i ] >= 0 ) ? BasisCert::kAtLower
                                                        : BasisCert::kAtUpper;
   else
    c.row_status[ i ] =
     ( std::abs( c.row_value[ i ] - c.row_lower[ i ] ) <=
       std::abs( c.row_value[ i ] - c.row_upper[ i ] ) ) ?
     BasisCert::kAtLower : BasisCert::kAtUpper;

 // the basic variables, in the order of the factorization of CPLEX, which
 // is that of this basis
 f_cert_tau.assign( r , 1 );
 for( int k = 0 ; k < r ; ++k ) {
  if( ( head[ k ] >= n ) || ( head[ k ] < - r ) )
   return;
  c.basic[ k ] = head[ k ];
  if( head[ k ] >= 0 ) {
   if( c.col_status[ head[ k ] ] != BasisCert::kBasic )
    return;
   continue;
   }
  const int i = - head[ k ] - 1;
  if( c.row_status[ i ] != BasisCert::kBasic )
   return;
  f_cert_tau[ k ] = logical_sign( sns[ i ] , i , k );
  if( f_cert_tau[ k ] == 0 )
   return;
  }

 f_cert_method = method;
 c.ready = true;

 }  // end( CPXMILPSolver::keep_basis )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::rows_sides( const std::vector< char > & sns ,
                                const std::vector< double > & rhs ,
                                const std::vector< double > & rng ,
                                std::vector< double > & rl ,
                                std::vector< double > & ru )
{
 for( std::size_t i = 0 ; i < sns.size() ; ++i )
  switch( sns[ i ] ) {
   case( 'L' ): rl[ i ] = - CPX_INFBOUND; ru[ i ] = rhs[ i ]; break;
   case( 'G' ): rl[ i ] = rhs[ i ]; ru[ i ] = CPX_INFBOUND; break;
   case( 'E' ): rl[ i ] = ru[ i ] = rhs[ i ]; break;
   case( 'R' ):  // rhs <= A x <= rhs + rng, or the other way if rng < 0
    rl[ i ] = rhs[ i ] + std::min( rng[ i ] , 0.0 );
    ru[ i ] = rhs[ i ] + std::max( rng[ i ] , 0.0 );
    break;
   default:
    return( false );
   }
 return( true );

 }  // end( CPXMILPSolver::rows_sides )

/*--------------------------------------------------------------------------*/

double CPXMILPSolver::logical_sign( char sense , int i , int k )
{
 if( auto it = f_logical_sign.find( sense ) ; it != f_logical_sign.end() )
  return( it->second );

 std::vector< double > x( CPXgetnumrows( env , lp ) );
 if( CPXbinvcol( env , lp , i , x.data() ) )
  return( 0 );

 const double p = x[ k ];
 const double tau = ( std::abs( p - 1 ) <= 1e-9 ) ? 1 :
                    ( std::abs( p + 1 ) <= 1e-9 ) ? -1 : 0;
 if( tau != 0 )
  f_logical_sign[ sense ] = tau;
 return( tau );

 }  // end( CPXMILPSolver::logical_sign )

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::certify_bounds( void )
{
 f_cert_answer = 0;
 auto & c = f_cert;
 if( ! c.ready )
  return( kUnEval );

 const int n = CPXgetnumcols( env , lp );
 const int r = CPXgetnumrows( env , lp );
 if( free_ws || ( numquadrows > 0 ) ||
     ( CPXgetprobtype( env , lp ) != CPXPROB_LP ) ||
     ( std::size_t( n ) != c.col_value.size() ) ||
     ( std::size_t( r ) != c.row_value.size() ) ) {
  c.ready = false;  // not the problem whose basis is kept
  return( kUnEval );
  }

 // the bounds now
 std::vector< double > cl( n ) , cu( n ) , rl( r ) , ru( r ) , side( r ) ,
                       rng( r );
 std::vector< char > sns( r );
 if( ( n && ( CPXgetlb( env , lp , cl.data() , 0 , n - 1 ) ||
              CPXgetub( env , lp , cu.data() , 0 , n - 1 ) ) ) ||
     ( r && ( CPXgetrhs( env , lp , side.data() , 0 , r - 1 ) ||
              CPXgetsense( env , lp , sns.data() , 0 , r - 1 ) ||
              CPXgetrngval( env , lp , rng.data() , 0 , r - 1 ) ) ) ||
     ( ! rows_sides( sns , side , rng , rl , ru ) ) ) {
  c.ready = false;
  return( kUnEval );
  }

 double ptol = 1e-6;
 double dtol = 1e-6;
 CPXgetdblparam( env , CPXPARAM_Simplex_Tolerances_Feasibility , & ptol );
 CPXgetdblparam( env , CPXPARAM_Simplex_Tolerances_Optimality , & dtol );
 const double sgn = ( CPXgetobjsen( env , lp ) == CPX_MIN ) ? 1 : -1;

 // the columns of the nonbasic variables that move
 auto column = [ & ]( const std::vector< int > & cols ,
                      const std::vector< double > & move ,
                      std::vector< double > & rhs ) {
  std::vector< int > ind( std::max( r , 1 ) );
  std::vector< double > val( std::max( r , 1 ) );
  for( std::size_t h = 0 ; h < cols.size() ; ++h ) {
   int nz = 0 , beg = 0 , surplus = 0;
   if( CPXgetcols( env , lp , & nz , & beg , ind.data() , val.data() ,
                   int( ind.size() ) , & surplus , cols[ h ] , cols[ h ] ) )
    return( false );
   for( int e = 0 ; e < nz ; ++e )
    rhs[ ind[ e ] ] -= val[ e ] * move[ h ];
   }
  return( true );
  };

 // one solve with the factorization of CPLEX, the moves of the activities
 // of the basic rows with the sign of their slacks [see logical_sign()]
 auto solve = [ & ]( std::vector< double > & rhs ,
                     std::vector< double > & w ) {
  w = rhs;
  if( CPXftran( env , lp , w.data() ) )
   return( false );
  for( int k = 0 ; k < r ; ++k )
   w[ k ] *= f_cert_tau[ k ];
  return( true );
  };

 double value = 0;
 std::vector< double > xb;
 const int res = move_basis( cl , cu , rl , ru , sgn , CPX_INFBOUND , ptol ,
                             dtol , column , solve , value , & xb );
 if( res < 0 ) {
  c.ready = false;  // no factorization at hand
  return( kUnEval );
  }

 // the solution, as free_workspace() keeps it
 KeptSolution kept;
 kept.method = f_cert_method;
 kept.type = CPX_BASIC_SOLN;
 kept.dfeas = 1;
 kept.bestobj_err = CPXERR_NOT_MIP;
 kept.dj = c.col_dual;
 kept.pi = c.row_dual;

 if( res == 1 ) {  // still optimal: the new solution is the one kept
  kept.stat = CPX_STAT_OPTIMAL;
  kept.pfeas = 1;
  kept.objval = c.obj;
  kept.x = c.col_value;
  f_kept = std::move( kept );
  f_kept.valid = true;
  f_cert_answer = 1;
  return( sol_status = kOK );
  }

 // the value of the basic solution is the one of the dual solution of the
 // basis, a bound that may reach the cutoff: the solution is then that of
 // a dual simplex stopped by it [see set_lp_cutoff()]
 const double bound = value + constant_value;
 if( ( res == 2 ) &&
     ( ( sgn > 0 ) ? ( bound >= UpCutOff ) : ( bound <= LwCutOff ) ) ) {
  kept.stat = CPX_STAT_ABORT_DUAL_OBJ_LIM;
  kept.pfeas = 0;
  kept.objval = value;
  kept.x = std::move( xb );
  f_kept = std::move( kept );
  f_kept.valid = true;
  f_cert_answer = 2;
  f_cert_bound = bound;
  return( sol_status = kCutOff );
  }

 return( kUnEval );

 }  // end( CPXMILPSolver::certify_bounds )

/*--------------------------------------------------------------------------*/

double CPXMILPSolver::max_row_violation( void ) const
{
 const int r = CPXgetnumrows( env , lp );
 if( r <= 0 )
  return( 0 );

 std::vector< double > ax( r ) , rhs( r ) , rng( r );
 std::vector< char > sense( r );
 if( CPXgetax( env , lp , ax.data() , 0 , r - 1 ) ||
     CPXgetrhs( env , lp , rhs.data() , 0 , r - 1 ) ||
     CPXgetsense( env , lp , sense.data() , 0 , r - 1 ) ||
     CPXgetrngval( env , lp , rng.data() , 0 , r - 1 ) )
  return( 0 );

 double viol = 0;
 for( int i = 0 ; i < r ; ++i ) {
  double lo = - CPX_INFBOUND;
  double hi = CPX_INFBOUND;
  switch( sense[ i ] ) {
   case( 'L' ): hi = rhs[ i ]; break;
   case( 'G' ): lo = rhs[ i ]; break;
   case( 'E' ): lo = hi = rhs[ i ]; break;
   case( 'R' ): lo = std::min( rhs[ i ] , rhs[ i ] + rng[ i ] );
                hi = std::max( rhs[ i ] , rhs[ i ] + rng[ i ] );
                break;
   }
  const double v = std::max( lo - ax[ i ] , ax[ i ] - hi );
  if( v > 0 )
   viol = std::max( viol , v / std::max( 1.0 , std::abs( rhs[ i ] ) ) );
  }
 return( viol );

 }  // end( CPXMILPSolver::max_row_violation )

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::optimize_ipm_fallback( bool is_qp )
{
 const int mpar = is_qp ? CPXPARAM_QPMethod : CPXPARAM_LPMethod;
 int method = CPX_ALG_AUTOMATIC;
 CPXgetintparam( env , mpar , & method );
 if( ( ipm_fallback <= 0 ) || ( method == CPX_ALG_BARRIER ) )
  return( within_time( [ & ] {
   return( is_qp ? CPXqpopt( env , lp ) : CPXlpopt( env , lp ) ); } ) );

 // the simplex stops at the smaller of the two limits, and only if it is
 // that of intIPMFallback the barrier takes over
 CPXLONG limit = 0;
 CPXgetlongparam( env , CPXPARAM_Simplex_Limits_Iterations , & limit );
 const bool own = ( ipm_fallback < limit );
 if( own )
  CPXsetlongparam( env , CPXPARAM_Simplex_Limits_Iterations , ipm_fallback );

 int status = within_time( [ & ] {
  return( is_qp ? CPXqpopt( env , lp ) : CPXlpopt( env , lp ) ); } );

 if( own )
  CPXsetlongparam( env , CPXPARAM_Simplex_Limits_Iterations , limit );

 if( status || ( ! own ) ||
     ( CPXgetstat( env , lp ) != CPX_STAT_ABORT_IT_LIM ) )
  return( status );

 // the barrier gets what the simplex has left
 return( within_time( [ this ] { return( CPXbaropt( env , lp ) ); } ) );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::solve_or_one_thread(
                               const std::function< int( void ) > & solve )
{
 const int status = within_time( solve );
 if( status != CPXERR_THREAD_FAILED )
  return( status );

 int threads = 0;
 if( CPXgetintparam( env , CPXPARAM_Threads , & threads ) ||
     ( threads == 1 ) ||
     CPXsetintparam( env , CPXPARAM_Threads , 1 ) )
  return( status );

 // CPXPARAM_Threads is given back also when solve() throws
 struct ThreadsBack {
  CPXENVptr env;
  int threads;
  ~ThreadsBack() { CPXsetintparam( env , CPXPARAM_Threads , threads ); }
  } threads_back{ env , threads };
 return( within_time( solve ) );

 }  // end( CPXMILPSolver::solve_or_one_thread )

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::within_time( const std::function< int( void ) > & solve )
{
 double own = CPX_INFBOUND;
 CPXgetdblparam( env , CPXPARAM_TimeLimit , & own );
 const double limit = ( own < CPX_INFBOUND ) ? time_left( own ) : own;
 if( limit < own )
  CPXsetdblparam( env , CPXPARAM_TimeLimit , limit );

 const int status = solve();

 if( limit < own )
  CPXsetdblparam( env , CPXPARAM_TimeLimit , own );
 return( status );

 }  // end( CPXMILPSolver::within_time )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::free_workspace( void )
{
 const int n = CPXgetnumcols( env , lp );
 const int r = CPXgetnumrows( env , lp );

 KeptSolution kept;
 kept.x.resize( n );
 kept.dj.resize( n );
 kept.pi.resize( r );
 kept.stat = CPXgetstat( env , lp );
 if( CPXsolninfo( env , lp , & kept.method , & kept.type , & kept.pfeas ,
                  & kept.dfeas ) ||
     CPXgetobjval( env , lp , & kept.objval ) ||
     ( n && ( CPXgetx( env , lp , kept.x.data() , 0 , n - 1 ) ||
              CPXgetdj( env , lp , kept.dj.data() , 0 , n - 1 ) ) ) ||
     ( r && CPXgetpi( env , lp , kept.pi.data() , 0 , r - 1 ) ) )
  return;  // a solution that cannot be read whole is left in the problem

 kept.bestobj_err = CPXgetbestobjval( env , lp , & kept.bestobjval );

 // the basis, which a solve that ends without one (say, a barrier without
 // crossover) does not have: the next solve then starts cold
 std::vector< int > cstat( n ) , rstat( r );
 if( CPXgetbase( env , lp , n ? cstat.data() : nullptr ,
                 r ? rstat.data() : nullptr ) ) {
  cstat.clear();
  rstat.clear();
  }

 int status = 0;
 auto copy = CPXcloneprob( env , lp , & status );
 if( status || ( ! copy ) )
  return;

 CPXfreeprob( env , & lp );
 lp = copy;

 f_kept = std::move( kept );
 f_kept.valid = true;
 f_pool_sol = -1;  // the copy of the problem has no pool
 f_pool_order.clear();
 f_pool_vals.clear();
 f_pool_next = 0;
 f_cstat = std::move( cstat );
 f_rstat = std::move( rstat );

 }  // end( CPXMILPSolver::free_workspace )

/*--------------------------------------------------------------------------*/

State * CPXMILPSolver::get_State( void ) const
{
 auto st = std::make_unique< MILPSolverState >();
 st->solver = classname();
 if( ( ! f_cstat.empty() ) || ( ! f_rstat.empty() ) ) {
  st->col_stat = f_cstat;
  st->row_stat = f_rstat;
  get_col_bounds( *st );
  return( st.release() );
  }

 int method , type , pfeas , dfeas;
 if( ( ! lp ) ||
     CPXsolninfo( env , lp , & method , & type , & pfeas , & dfeas ) ||
     ( type != CPX_BASIC_SOLN ) )
  return( MILPSolver::get_State() );

 st->col_stat.resize( CPXgetnumcols( env , lp ) );
 st->row_stat.resize( CPXgetnumrows( env , lp ) );
 if( CPXgetbase( env , lp ,
		 st->col_stat.empty() ? nullptr : st->col_stat.data() ,
		 st->row_stat.empty() ? nullptr : st->row_stat.data() ) )
  return( MILPSolver::get_State() );
 get_col_bounds( *st );
 return( st.release() );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::put_State( const State & state )
{
 auto st = dynamic_cast< const MILPSolverState * >( & state );
 if( ( ! st ) || ( st->solver != classname() ) )
  return;

 put_col_bounds( *st );
 f_cstat = st->col_stat;
 f_rstat = st->row_stat;
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::put_State( State && state )
{
 auto st = dynamic_cast< MILPSolverState * >( & state );
 if( ( ! st ) || ( st->solver != classname() ) )
  return;

 put_col_bounds( *st );
 f_cstat = std::move( st->col_stat );
 f_rstat = std::move( st->row_stat );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::restore_basis( void )
{
 if( f_cstat.empty() && f_rstat.empty() )
  return;

 auto cstat = std::move( f_cstat );
 auto rstat = std::move( f_rstat );
 f_cstat.clear();
 f_rstat.clear();

 const int n = CPXgetnumcols( env , lp );
 const int r = CPXgetnumrows( env , lp );
 if( ( std::size_t( n ) != cstat.size() ) ||
     ( std::size_t( r ) != rstat.size() ) )
  return;

 // a deleted row whose slack was nonbasic, or a deleted column that was
 // basic, leaves a number of basic statuses other than that of the rows:
 // the slacks of the last rows make it up, and CPLEX repairs the basis if
 // it comes out singular; if it cannot be made up, the solve starts cold
 int nb = int( std::count( cstat.begin() , cstat.end() , CPX_BASIC ) +
               std::count( rstat.begin() , rstat.end() , CPX_BASIC ) );
 for( int i = r ; ( nb != r ) && ( i-- > 0 ) ; )
  if( ( nb > r ) == ( rstat[ i ] == CPX_BASIC ) ) {
   if( nb > r ) {
    rstat[ i ] = CPX_AT_LOWER;
    --nb;
    }
   else {
    rstat[ i ] = CPX_BASIC;
    ++nb;
    }
   }
 if( nb != r )
  return;

 // a basis CPLEX refuses leaves the problem with none, i.e., the solve
 // starts cold, which is all there is to do about it
 CPXcopybase( env , lp , n ? cstat.data() : nullptr ,
              r ? rstat.data() : nullptr );

 }  // end( CPXMILPSolver::restore_basis )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::basis_add( int k , const std::vector< double > & lb ,
                               const std::vector< double > & ub )
{
 if( f_cstat.empty() && f_rstat.empty() )  // no basis is kept
  return;

 f_rstat.insert( f_rstat.end() , k , CPX_BASIC );

 for( std::size_t i = 0 ; i < lb.size() ; ++i )
  if( lb[ i ] > -CPX_INFBOUND )
   f_cstat.push_back( CPX_AT_LOWER );
  else
   f_cstat.push_back( ub[ i ] < CPX_INFBOUND ? CPX_AT_UPPER
                                             : CPX_FREE_SUPER );

 }  // end( CPXMILPSolver::basis_add )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::basis_del( const std::vector< int > & del , bool rows )
{
 if( f_cstat.empty() && f_rstat.empty() )  // no basis is kept
  return;

 // one pass, del being sorted
 auto & stat = rows ? f_rstat : f_cstat;
 std::size_t w = 0;
 for( std::size_t i = 0 , d = 0 ; i < stat.size() ; ++i )
  if( ( d < del.size() ) && ( int( i ) == del[ d ] ) )
   ++d;
  else
   stat[ w++ ] = stat[ i ];
 stat.resize( w );

 }  // end( CPXMILPSolver::basis_del )

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::dual_farkas( void )
{
 if( f_farkas_status < 0 ) {
  f_farkas_y.assign( numrows , 0 );
  f_farkas_proof = 0;
  f_farkas_status = CPXdualfarkas( env , lp , f_farkas_y.data() ,
                                   & f_farkas_proof );
  }

 return( f_farkas_status );

 }  // end( CPXMILPSolver::dual_farkas )

/*--------------------------------------------------------------------------*/

std::vector< double > CPXMILPSolver::get_obj_coefficients(
                                        const std::vector< int > & idx ) const
{
 std::vector< double > val( idx.size() );
 if( idx.empty() )
  return( val );

 // a call costs much more than a coefficient, so the whole range is read
 // unless it is far larger than the columns asked for
 const auto [ mn , mx ] = std::minmax_element( idx.begin() , idx.end() );
 const int lo = *mn;
 const int hi = *mx;
 if( std::size_t( hi - lo ) < 32 * idx.size() ) {
  std::vector< double > range( hi - lo + 1 );
  if( CPXgetobj( env , lp , range.data() , lo , hi ) )
   throw( std::runtime_error(
              "CPXMILPSolver::get_obj_coefficients: "
              "an error occurred in CPXgetobj()" ) );
  for( std::size_t i = 0 ; i < idx.size() ; ++i )
   val[ i ] = range[ idx[ i ] - lo ];
  }
 else
  for( std::size_t i = 0 ; i < idx.size() ; ++i )
   if( CPXgetobj( env , lp , & val[ i ] , idx[ i ] , idx[ i ] ) )
    throw( std::runtime_error(
               "CPXMILPSolver::get_obj_coefficients: "
               "an error occurred in CPXgetobj()" ) );

 return( val );

 }  // end( CPXMILPSolver::get_obj_coefficients )

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::sol_stat( void ) const
{
 return( f_kept.valid ? f_kept.stat : CPXgetstat( env , lp ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int CPXMILPSolver::sol_info( int * method , int * type , int * pfeas ,
                             int * dfeas ) const
{
 if( ! f_kept.valid )
  return( CPXsolninfo( env , lp , method , type , pfeas , dfeas ) );

 if( method ) *method = f_kept.method;
 if( type ) *type = f_kept.type;
 if( pfeas ) *pfeas = f_kept.pfeas;
 if( dfeas ) *dfeas = f_kept.dfeas;
 return( 0 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int CPXMILPSolver::sol_objval( double * value ) const
{
 if( ( ! f_kept.valid ) && ( f_pool_sol >= 0 ) ) {
  // that of its x [see new_var_solution()]
  *value = f_pool_vals[ f_pool_next - 1 ];
  return( 0 );
  }

 if( ! f_kept.valid )
  return( CPXgetobjval( env , lp , value ) );

 *value = f_kept.objval;
 return( 0 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int CPXMILPSolver::sol_bestobjval( double * value ) const
{
 if( ! f_kept.valid )
  return( CPXgetbestobjval( env , lp , value ) );

 if( f_kept.bestobj_err )
  return( f_kept.bestobj_err );
 *value = f_kept.bestobjval;
 return( 0 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

// a range of what free_workspace() has kept, with the error CPLEX gives for
// one outside the problem
static int kept_range( const std::vector< double > & v , double * out ,
                       int begin , int end )
{
 if( ( begin < 0 ) || ( end < begin - 1 ) ||
     ( std::size_t( end + 1 ) > v.size() ) )
  return( CPXERR_INDEX_RANGE );

 std::copy( v.begin() + begin , v.begin() + end + 1 , out );
 return( 0 );
 }

int CPXMILPSolver::sol_x( double * x , int begin , int end ) const
{
 if( ! f_kept.valid )
  return( CPXgetx( env , lp , x , begin , end ) );
 return( kept_range( f_kept.x , x , begin , end ) );
 }

int CPXMILPSolver::cur_x( double * x , int begin , int end ) const
{
 if( ( ! f_kept.valid ) && ( f_pool_sol >= 0 ) )
  return( CPXgetsolnpoolx( env , lp , f_pool_sol , x , begin , end ) );
 return( sol_x( x , begin , end ) );
 }

int CPXMILPSolver::sol_pi( double * pi , int begin , int end ) const
{
 if( ! f_kept.valid )
  return( CPXgetpi( env , lp , pi , begin , end ) );
 return( kept_range( f_kept.pi , pi , begin , end ) );
 }

int CPXMILPSolver::sol_dj( double * dj , int begin , int end ) const
{
 if( ! f_kept.valid )
  return( CPXgetdj( env , lp , dj , begin , end ) );
 return( kept_range( f_kept.dj , dj , begin , end ) );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::set_lp_cutoff( void )
{
 // the cutoff on the bound that the dual simplex certifies: the lower one
 // of a minimization, the upper one of a maximization [see dblUpCutOff and
 // dblLwCutOff in Solver.h]; CPLEX lacks the constant of the objective
 if( CPXgetprobtype( env , lp ) != CPXPROB_LP )
  return( false );
 const bool min = ( CPXgetobjsen( env , lp ) == CPX_MIN );
 const double cut = min ? UpCutOff : LwCutOff;
 if( ! std::isfinite( cut ) )
  return( false );

 f_lp_cutoff_par = min ? CPXPARAM_Simplex_Limits_UpperObj
                       : CPXPARAM_Simplex_Limits_LowerObj;
 CPXgetdblparam( env , f_lp_cutoff_par , & f_saved_cutoff );
 CPXgetintparam( env , CPXPARAM_LPMethod , & f_saved_method );
 CPXsetdblparam( env , f_lp_cutoff_par , cut - constant_value );
 CPXsetintparam( env , CPXPARAM_LPMethod , CPX_ALG_DUAL );
 return( true );

 }  // end( CPXMILPSolver::set_lp_cutoff )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::reset_lp_cutoff( void )
{
 CPXsetdblparam( env , f_lp_cutoff_par , f_saved_cutoff );
 CPXsetintparam( env , CPXPARAM_LPMethod , f_saved_method );

 }  // end( CPXMILPSolver::reset_lp_cutoff )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::set_objective_limit( double limit )
{
 // the cutoff of the search, the upper one of a minimization and the lower
 // one of a maximization; CPLEX lacks the constant of the objective
 const bool min = ( CPXgetobjsen( env , lp ) == CPX_MIN );
 f_est_limit_par = min ? CPXPARAM_MIP_Tolerances_UpperCutoff
                       : CPXPARAM_MIP_Tolerances_LowerCutoff;
 CPXgetdblparam( env , f_est_limit_par , & f_saved_est_limit );
 const double lim = limit - constant_value;
 if( min ? ( lim >= f_saved_est_limit ) : ( lim <= f_saved_est_limit ) )
  return( false );
 CPXsetdblparam( env , f_est_limit_par , lim );
 return( true );

 }  // end( CPXMILPSolver::set_objective_limit )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::reset_objective_limit( void )
{
 CPXsetdblparam( env , f_est_limit_par , f_saved_est_limit );

 }  // end( CPXMILPSolver::reset_objective_limit )

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::decode_mip_status( int status )
{
 DEBUG_LOG( "CPXgetstat() returned " << status << std::endl );

 /* The following are the symbols that may represent the status of
 * a CPLEX solution as returned by CPXgetstat() in case of a a MIP,
 * as listed in CPLEX Callable Library API manual.
 * Some cases are commented out as they should never occur in the
 * conditions posed by CPXMILPSolver. */

 switch( status ) {
  case( CPXMIP_ABORT_FEAS ):
   // Stopped, but an integer solution exists.
  case( CPXMIP_ABORT_INFEAS ):
   // Stopped; no integer solution.
  case( CPXMIP_ABORT_RELAXATION_UNBOUNDED ):
   // Could not bound convex relaxation of nonconvex (MI)QP.
   return( kError );
  case( CPXMIP_DETTIME_LIM_FEAS ):
   // Deterministic time limit exceeded, but integer solution exists.
  case( CPXMIP_DETTIME_LIM_INFEAS ):
   // Deterministic time limit exceeded; no integer solution.
   return( kStopTime );
  case( CPXMIP_FAIL_FEAS ):
   // Terminated because of an error, but integer solution exists: it is
   // given with no accuracy promise attached, as that of CPX_STAT_NUM_BEST
   return( kLowPrecision );
  case( CPXMIP_FAIL_FEAS_NO_TREE ):
   // Out of memory, no tree available, integer solution exists.
  case( CPXMIP_FAIL_INFEAS ):
   // Terminated because of an error; no integer solution.
  case( CPXMIP_FAIL_INFEAS_NO_TREE ):
   // Out of memory, no tree available, no integer solution.
   return( kError );
  case( CPXMIP_INFEASIBLE ):
   // Solution is integer infeasible.
   return( kInfeasible );
  case( CPXMIP_INForUNBD ):
   // Problem has been proven either infeasible or unbounded.
   //!! note: this is typically given by the preprocessor when it finds an
   //!!       easy dual unfeasible ray: since a dual feasible solution has
   //!!       not been constructed yet it is not formally possible to declare
   //!!       the problem unbounded, but both an empty primal and an empty
   //!!       dual is a rare occurrence, so the most likely correct answer is
   //!!       that the problem is unbounded
   //!!   return( kInfeasible );
   return( kUnbounded );
  case( CPXMIP_MEM_LIM_FEAS ):
   // Limit on tree memory has been reached, but an integer solution exists.
  case( CPXMIP_MEM_LIM_INFEAS ):
   // Limit on tree memory has been reached; no integer solution.
   return( kError );
  case( CPXMIP_NODE_LIM_FEAS ):
   // Node limit has been exceeded but integer solution exists.
  case( CPXMIP_NODE_LIM_INFEAS ):
   // Node limit has been reached; no integer solution.
   return( kStopIter );
  case( CPXMIP_OPTIMAL ):
   // An optimal integer solution has been found.
  case( CPXMIP_OPTIMAL_INFEAS ):
   // Problem is optimal with unscaled infeasibilities.
  case( CPXMIP_OPTIMAL_TOL ):
   // An optimal solution within the tolerance defined by
   // the relative or absolute MIP gap has been found.
  case( CPXMIP_SOL_LIM ):
   // The limit on mixed integer solutions has been reached.
   return( kOK );
  case( CPXMIP_TIME_LIM_FEAS ):
   // Time limit exceeded, but integer solution exists.
  case( CPXMIP_TIME_LIM_INFEAS ):
   // Time limit exceeded; no integer solution.
   return( kStopTime );
  case( CPXMIP_UNBOUNDED ):
   // Problem has an unbounded ray.
   return( kUnbounded );
   // case( CPXMIP_ABORT_RELAXED ):
   // case( CPXMIP_FEASIBLE ):
   // case( CPXMIP_FEASIBLE_RELAXED_INF ):
   // case( CPXMIP_FEASIBLE_RELAXED_QUAD ):
   // case( CPXMIP_FEASIBLE_RELAXED_SUM ):
   // case( CPXMIP_POPULATESOL_LIM ):
   // case( CPXMIP_OPTIMAL_POPULATED ):
   // case( CPXMIP_OPTIMAL_POPULATED_TOL ):
   // case( CPXMIP_OPTIMAL_RELAXED_INF ):
   // case( CPXMIP_OPTIMAL_RELAXED_QUAD ):
   // case( CPXMIP_OPTIMAL_RELAXED_SUM ):
  default:;
  }

 throw( std::runtime_error(
            "CPXMILPSolver::decode_mip_status: "
            "CPXgetstat() returned unknown status " +
            std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::decode_lqp_status( int status )
{
 DEBUG_LOG( "CPXgetstat() returned " << status << std::endl );

 /* The following are the symbols that may represent the status of
  * a CPLEX solution as returned by CPXgetstat() in case of a LP/QP,
  * or by CPXgetsubstat() in case of a subproblem of a MIP,
  * as listed in CPLEX Callable Library API manual.
  * Some cases are commented out as they should never occur in the
  * conditions posed by CPXMILPSolver. */

 switch( status ) {
  case( CPX_STAT_ABORT_DETTIME_LIM ):
   // Stopped due to a deterministic time limit.
   return( kStopTime );
  case( CPX_STAT_ABORT_DUAL_OBJ_LIM ):
   // Stopped due to a limit on the dual objective.
   return( kError );
  case( CPX_STAT_ABORT_IT_LIM ):
   // Stopped due to limit on number of iterations.
   return( kStopIter );
  case( CPX_STAT_ABORT_OBJ_LIM ):
   // Stopped due to an objective limit.
   return( kError );
  case( CPX_STAT_ABORT_PRIM_OBJ_LIM ):
   // A feasible primal sequence reached the objective limit. This is the
   // threshold-based unboundedness certificate described by Solver::
   // set_unbounded_threshold(), even when CPLEX stops before constructing an
   // explicit unbounded ray (notably for unbounded convex QPs).
   return( kUnbounded );
  case( CPX_STAT_ABORT_TIME_LIM ):
   // Stopped due to a time limit.
   return( kStopTime );
  case( CPX_STAT_ABORT_USER ):
   // Stopped due to a request from the user.
   return( kError );
  case( CPX_STAT_BENDERS_NUM_BEST ):
   // Solution is infeasible, but cannot be cut with
   // a Benders cut due to numerical difficulties.
  case( CPX_STAT_INFEASIBLE ):
   // Problem has been proven infeasible.
   return( kInfeasible );
  case( CPX_STAT_INForUNBD ):
   // Problem has been proven either infeasible or unbounded.
   //!! note: this is typically given by the preprocessor when it finds an
   //!!       easy dual unfeasible ray: since a dual feasible solution has
   //!!       not been constructed yet it is not formally possible to declare
   //!!       the problem unbounded, but both an empty primal and an empty
   //!!       dual is a rare occurrence, so the most likely correct answer is
   //!!       that the problem is unbounded
   //!! return( kInfeasible );
   return( kUnbounded );
  case( CPX_STAT_NUM_BEST ):
   // Solution is available, but not proved optimal,
   // due to numeric difficulties during optimization.
   return( kLowPrecision );
  case( CPX_STAT_OPTIMAL ):
   // Optimal solution is available.
  case( CPX_STAT_OPTIMAL_FACE_UNBOUNDED ):
   // Model has an unbounded optimal face.
   return( kOK );
  case( CPX_STAT_OPTIMAL_INFEAS ):
   // Optimal solution is available, but with infeasibilities after unscaling.
   return( kLowPrecision );
  case( CPX_STAT_UNBOUNDED ):
   // Problem has an unbounded ray.
   return( kUnbounded );
   // case( CPX_STAT_CONFLICT_ABORT_CONTRADICTION ):
   // case( CPX_STAT_CONFLICT_ABORT_DETTIME_LIM ):
   // case( CPX_STAT_CONFLICT_ABORT_IT_LIM ):
   // case( CPX_STAT_CONFLICT_ABORT_MEM_LIM ):
   // case( CPX_STAT_CONFLICT_ABORT_NODE_LIM ):
   // case( CPX_STAT_CONFLICT_ABORT_OBJ_LIM ):
   // case( CPX_STAT_CONFLICT_ABORT_TIME_LIM ):
   // case( CPX_STAT_CONFLICT_ABORT_USER ):
   // case( CPX_STAT_CONFLICT_FEASIBLE ):
   // case( CPX_STAT_CONFLICT_MINIMAL ):
   // case( CPX_STAT_FEASIBLE ):
   // case( CPX_STAT_FEASIBLE_RELAXED_INF ):
   // case( CPX_STAT_FEASIBLE_RELAXED_QUAD ):
   // case( CPX_STAT_FEASIBLE_RELAXED_SUM ):
   // case( CPX_STAT_FIRSTORDER ):
   // case( CPX_STAT_MULTIOBJ_INFEASIBLE ):
   // case( CPX_STAT_MULTIOBJ_INForUNBD ):
   // case( CPX_STAT_MULTIOBJ_NON_OPTIMAL ):
   // case( CPX_STAT_MULTIOBJ_OPTIMAL ):
   // case( CPX_STAT_MULTIOBJ_STOPPED ):
   // case( CPX_STAT_MULTIOBJ_UNBOUNDED ):
   // case( CPX_STAT_OPTIMAL_RELAXED_INF ):
   // case( CPX_STAT_OPTIMAL_RELAXED_QUAD ):
   // case( CPX_STAT_OPTIMAL_RELAXED_SUM ):
  default:;
  }

 throw( std::runtime_error(
            "CPXMILPSolver::decode_lqp_status: "
            "CPXgetstat() returned unknown status " +
            std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::decode_cpx_error( int error )
{
 DEBUG_LOG( "CPLEX returned " << error << std::endl );

 /* The following symbols represent error codes returned by CPLEX, for
  * example by CPXlpopt(), CPXqpopt() and CPXmipopt(). Not all codes are
  * returned by all the methods, and it's hard to know what returns what
  * without doing extensive tests. So we are implementing just the ones we
  * encounter as we go. */
 switch( error ) {
  // case( CPXERR_ABORT_STRONGBRANCH ):
  // case( CPXERR_ADJ_SIGN_QUAD ):
  // case( CPXERR_ADJ_SIGNS ):
  // case( CPXERR_ADJ_SIGN_SENSE ):
  // case( CPXERR_ARC_INDEX_RANGE ):
  // case( CPXERR_ARRAY_BAD_SOS_TYPE ):
  // case( CPXERR_ARRAY_NOT_ASCENDING ):
  // case( CPXERR_ARRAY_TOO_LONG ):
  // case( CPXERR_BAD_ARGUMENT ):
  // case( CPXERR_BAD_BOUND_SENSE ):
  // case( CPXERR_BAD_BOUND_TYPE ):
  // case( CPXERR_BAD_CHAR ):
  // case( CPXERR_BAD_CTYPE ):
  // case( CPXERR_BAD_DECOMPOSITION ):
  // case( CPXERR_BAD_DIRECTION ):
  // case( CPXERR_BAD_EXPONENT ):
  // case( CPXERR_BAD_EXPO_RANGE ):
  // case( CPXERR_BAD_FILETYPE ):
  // case( CPXERR_BAD_ID ):
  // case( CPXERR_BAD_INDCONSTR ):
  // case( CPXERR_BAD_INDICATOR ):
  // case( CPXERR_BAD_INDTYPE ):
  // case( CPXERR_BAD_LAZY_UCUT ):
  // case( CPXERR_BAD_LUB ):
  // case( CPXERR_BAD_METHOD ):
  // case( CPXERR_BAD_MULTIOBJ_ATTR ):
  // case( CPXERR_BAD_NUMBER ):
  // case( CPXERR_BAD_OBJ_SENSE ):
  // case( CPXERR_BAD_PARAM_NAME ):
  // case( CPXERR_BAD_PARAM_NUM ):
  // case( CPXERR_BAD_PIVOT ):
  // case( CPXERR_BAD_PRIORITY ):
  // case( CPXERR_BAD_PROB_TYPE ):
  // case( CPXERR_BAD_ROW_ID ):
  // case( CPXERR_BAD_SECTION_BOUNDS ):
  // case( CPXERR_BAD_SECTION_ENDATA ):
  // case( CPXERR_BAD_SECTION_QMATRIX ):
  // case( CPXERR_BAD_SENSE ):
  // case( CPXERR_BAD_SOS_TYPE ):
  // case( CPXERR_BAD_STATUS ):
  // case( CPXERR_BAS_FILE_SHORT ):
  // case( CPXERR_BAS_FILE_SIZE ):
  // case( CPXERR_BENDERS_MASTER_SOLVE ):
  // case( CPXERR_CALLBACK ):
  // case( CPXERR_CALLBACK_INCONSISTENT ):
  // case( CPXERR_CAND_NOT_POINT ):
  // case( CPXERR_CAND_NOT_RAY ):
  // case( CPXERR_CNTRL_IN_NAME ):
  // case( CPXERR_COL_INDEX_RANGE ):
  // case( CPXERR_COL_REPEAT_PRINT ):
  // case( CPXERR_COL_REPEATS ):
  // case( CPXERR_COL_ROW_REPEATS ):
  // case( CPXERR_COL_UNKNOWN ):
  // case( CPXERR_CONFLICT_UNSTABLE ):
  // case( CPXERR_COUNT_OVERLAP ):
  // case( CPXERR_COUNT_RANGE ):
  // case( CPXERR_CPUBINDING_FAILURE ):
  // case( CPXERR_DBL_MAX ):
  // case( CPXERR_DECOMPRESSION ):
  // case( CPXERR_DETTILIM_STRONGBRANCH ):
  // case( CPXERR_DUP_ENTRY ):
  // case( CPXERR_DYNFUNC ):
  // case( CPXERR_DYNLOAD ):
  // case( CPXERR_ENCODING_CONVERSION ):
  // case( CPXERR_EXTRA_BV_BOUND ):
  // case( CPXERR_EXTRA_FR_BOUND ):
  // case( CPXERR_EXTRA_FX_BOUND ):
  // case( CPXERR_EXTRA_INTEND ):
  // case( CPXERR_EXTRA_INTORG ):
  // case( CPXERR_EXTRA_SOSEND ):
  // case( CPXERR_EXTRA_SOSORG ):
  // case( CPXERR_FAIL_OPEN_READ ):
  // case( CPXERR_FAIL_OPEN_WRITE ):
  // case( CPXERR_FILE_ENTRIES ):
  // case( CPXERR_FILE_FORMAT ):
  // case( CPXERR_FILE_IO ):
  // case( CPXERR_FILTER_VARIABLE_TYPE ):
  // case( CPXERR_ILL_DEFINED_PWL ):
  // case( CPXERR_INDEX_NOT_BASIC ):
  // case( CPXERR_INDEX_RANGE ):
  // case( CPXERR_INDEX_RANGE_HIGH ):
  // case( CPXERR_INDEX_RANGE_LOW ):
  // case( CPXERR_IN_INFOCALLBACK ):
  // case( CPXERR_INT_TOO_BIG ):
  // case( CPXERR_INT_TOO_BIG_INPUT ):
  // case( CPXERR_INVALID_NUMBER ):
  // case( CPXERR_LIMITS_TOO_BIG ):
  // case( CPXERR_LINE_TOO_LONG ):
  // case( CPXERR_LO_BOUND_REPEATS ):
  // case( CPXERR_LOCK_CREATE ):
  // case( CPXERR_LP_NOT_IN_ENVIRONMENT ):
  // case( CPXERR_LP_PARSE ):
  // case( CPXERR_MASTER_SOLVE ):
  // case( CPXERR_MIPSEARCH_WITH_CALLBACKS ):
  // case( CPXERR_MISS_SOS_TYPE ):
  // case( CPXERR_MSG_NO_CHANNEL ):
  // case( CPXERR_MSG_NO_FILEPTR ):
  // case( CPXERR_MSG_NO_FUNCTION ):
  // case( CPXERR_MULTIOBJ_SUBPROB_SOLVE ):
  // case( CPXERR_MULTIPLE_PROBS_IN_REMOTE_ENVIRONMENT ):
  // case( CPXERR_NAME_CREATION ):
  // case( CPXERR_NAME_NOT_FOUND ):
  // case( CPXERR_NAME_TOO_LONG ):
  // case( CPXERR_NAN ):
  // case( CPXERR_NEED_OPT_SOLN ):
  // case( CPXERR_NEGATIVE_SURPLUS ):
  // case( CPXERR_NET_DATA ):
  // case( CPXERR_NET_FILE_SHORT ):
  // case( CPXERR_NO_BARRIER_SOLN ):
  // case( CPXERR_NO_BASIC_SOLN ):
  // case( CPXERR_NO_BASIS ):
  // case( CPXERR_NO_BOUND_SENSE ):
  // case( CPXERR_NO_BOUND_TYPE ):
  // case( CPXERR_NO_COLUMNS_SECTION ):
  // case( CPXERR_NO_CONFLICT ):
  // case( CPXERR_NO_DECOMPOSITION ):
  // case( CPXERR_NO_OBJ_NAME ):
  // case( CPXERR_NODE_INDEX_RANGE ):
  // case( CPXERR_NODE_ON_DISK ):
  // case( CPXERR_NO_DUAL_SOLN ):
  // case( CPXERR_NO_ENDATA ):
  // case( CPXERR_NO_ENVIRONMENT ):
  // case( CPXERR_NO_FILENAME ):
  // case( CPXERR_NO_ID ):
  // case( CPXERR_NO_ID_FIRST ):
  // case( CPXERR_NO_INT_X ):
  // case( CPXERR_NO_KAPPASTATS ):
  // case( CPXERR_NO_LU_FACTOR ):
  // case( CPXERR_NO_MEMORY ):
  // case( CPXERR_NO_MIPSTART ):
  // case( CPXERR_NO_NAMES ):
  // case( CPXERR_NO_NAME_SECTION ):
  // case( CPXERR_NO_NORMS ):
  // case( CPXERR_NO_NUMBER_BOUND ):
  // case( CPXERR_NO_NUMBER ):
  // case( CPXERR_NO_NUMBER_FIRST ):
  // case( CPXERR_NO_OBJECTIVE ):
  // case( CPXERR_NO_OBJ_SENSE ):
  // case( CPXERR_NO_OPERATOR ):
  // case( CPXERR_NO_OP_OR_SENSE ):
  // case( CPXERR_NO_ORDER ):
  // case( CPXERR_NO_PROBLEM ):
  // case( CPXERR_NO_QP_OPERATOR ):
  // case( CPXERR_NO_QUAD_EXP ):
  // case( CPXERR_NO_RHS_COEFF ):
  // case( CPXERR_NO_RHS_IN_OBJ ):
  // case( CPXERR_NO_ROW_NAME ):
  // case( CPXERR_NO_ROW_SENSE ):
  // case( CPXERR_NO_ROWS_SECTION ):
  // case( CPXERR_NO_SENSIT ):
  // case( CPXERR_NO_SOLN ):
  // case( CPXERR_NO_SOLNPOOL ):
  // case( CPXERR_NO_SOS ):
  // case( CPXERR_NO_TREE ):
  // case( CPXERR_NOT_DUAL_UNBOUNDED ):
  // case( CPXERR_NOT_FIXED ):
  // case( CPXERR_NOT_FOR_BENDERS ):
  // case( CPXERR_NOT_FOR_DISTMIP ):
  // case( CPXERR_NOT_FOR_MIP ):
  // case( CPXERR_NOT_FOR_MULTIOBJ ):
  // case( CPXERR_NOT_FOR_QCP ):
  // case( CPXERR_NOT_FOR_QP ):
  // case( CPXERR_NOT_MILPCLASS ):
  // case( CPXERR_NOT_MIN_COST_FLOW ):
  // case( CPXERR_NOT_MIP ):
  // case( CPXERR_NOT_MIQPCLASS ):
  // case( CPXERR_NOT_ONE_PROBLEM ):
  // case( CPXERR_NOT_QP ):
  // case( CPXERR_NOT_SAV_FILE ):
  // case( CPXERR_NOT_UNBOUNDED ):
  // case( CPXERR_NO_VECTOR_SOLN ):
  // case( CPXERR_NULL_POINTER ):
  // case( CPXERR_ORDER_BAD_DIRECTION ):
  // case( CPXERR_OVERFLOW ):
  // case( CPXERR_PARAM_INCOMPATIBLE ):
  // case( CPXERR_PARAM_TOO_BIG ):
  // case( CPXERR_PARAM_TOO_SMALL ):
  // case( CPXERR_PRESLV_ABORT ):
  // case( CPXERR_PRESLV_BAD_PARAM ):
  // case( CPXERR_PRESLV_BASIS_MEM ):
  // case( CPXERR_PRESLV_COPYORDER ):
  // case( CPXERR_PRESLV_COPYSOS ):
  // case( CPXERR_PRESLV_CRUSHFORM ):
  // case( CPXERR_PRESLV_DETTIME_LIM ):
  // case( CPXERR_PRESLV_DUAL ):
  // case( CPXERR_PRESLV_FAIL_BASIS ):
  // case( CPXERR_PRESLV_INF ):
  // case( CPXERR_PRESLV_INForUNBD ):
  // case( CPXERR_PRESLV_NO_BASIS ):
  // case( CPXERR_PRESLV_NO_PROB ):
  // case( CPXERR_PRESLV_SOLN_MIP ):
  // case( CPXERR_PRESLV_SOLN_QP ):
  // case( CPXERR_PRESLV_START_LP ):
  // case( CPXERR_PRESLV_TIME_LIM ):
  // case( CPXERR_PRESLV_UNBD ):
  // case( CPXERR_PRESLV_UNCRUSHFORM ):
  // case( CPXERR_PRIIND ):
  // case( CPXERR_PRM_DATA ):
  // case( CPXERR_PROTOCOL ):
  // case( CPXERR_QCP_SENSE ):
  // case( CPXERR_QCP_SENSE_FILE ):
  // case( CPXERR_Q_DIVISOR ):
  // case( CPXERR_Q_DUP_ENTRY ):
  // case( CPXERR_Q_NOT_INDEF ):
  case( CPXERR_Q_NOT_POS_DEF ):{
    throw( std::logic_error(
               "CPXMILPSolver::decode_cpx_error: the Q matrix associated "
               "with the quadratic objective or with a quadratic constraint "
               "must be positive semi-definite for minimizations or "
               "negative semi-definite for maximizations" ) );
    return( kError );
   }
  // case( CPXERR_Q_NOT_SYMMETRIC ):
  // case( CPXERR_QUAD_EXP_NOT_2 ):
  // case( CPXERR_QUAD_IN_ROW ):
  // case( CPXERR_RANGE_SECTION_ORDER ):
  // case( CPXERR_RESTRICTED_VERSION ):
  // case( CPXERR_RHS_IN_OBJ ):
  // case( CPXERR_RIMNZ_REPEATS ):
  // case( CPXERR_RIM_REPEATS ):
  // case( CPXERR_RIM_ROW_REPEATS ):
  // case( CPXERR_ROW_INDEX_RANGE ):
  // case( CPXERR_ROW_REPEAT_PRINT ):
  // case( CPXERR_ROW_REPEATS ):
  // case( CPXERR_ROW_UNKNOWN ):
  // case( CPXERR_SAV_FILE_DATA ):
  // case( CPXERR_SAV_FILE_VALUE ):
  // case( CPXERR_SAV_FILE_WRITE ):
  // case( CPXERR_SBASE_ILLEGAL ):
  // case( CPXERR_SBASE_INCOMPAT ):
  // case( CPXERR_SINGULAR ):
  // case( CPXERR_STR_PARAM_TOO_LONG ):
  // case( CPXERR_SUBPROB_SOLVE ):
   // CPXmipopt failed to solve one of the subproblems in the
   // branch-and-cut tree. This failure can be due to a limit
   // (for example, an iteration limit) or due to numeric trouble.
  // case( CPXERR_SYNCPRIM_CREATE ):
  // case( CPXERR_SYSCALL ):
  // case( CPXERR_THREAD_FAILED ):
  // case( CPXERR_TILIM_CONDITION_NO ):
  // case( CPXERR_TILIM_STRONGBRANCH ):
  // case( CPXERR_TOO_MANY_COEFFS ):
  // case( CPXERR_TOO_MANY_COLS ):
  // case( CPXERR_TOO_MANY_RIMNZ ):
  // case( CPXERR_TOO_MANY_RIMS ):
  // case( CPXERR_TOO_MANY_ROWS ):
  // case( CPXERR_TOO_MANY_THREADS ):
  // case( CPXERR_TREE_MEMORY_LIMIT ):
  // case( CPXERR_TUNE_MIXED ):
  // case( CPXERR_UNIQUE_WEIGHTS ):
  // case( CPXERR_UNSUPPORTED_CONSTRAINT_TYPE ):
  // case( CPXERR_UNSUPPORTED_OPERATION ):
  // case( CPXERR_UP_BOUND_REPEATS ):
  // case( CPXERR_WORK_FILE_OPEN ):
  // case( CPXERR_WORK_FILE_READ ):
  // case( CPXERR_WORK_FILE_WRITE ):
  // case( CPXERR_XMLPARSE ):
  default:
   return( kError + error );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue CPXMILPSolver::get_lb( void )
{
 OFValue lower_bound = 0;
 int probtype = CPXgetprobtype( env , lp );

 switch( CPXgetobjsen( env, lp ) ) {
  case( CPX_MIN ):  // Minimization problem - - - - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): lower_bound = Inf< OFValue >();  break;
    // a solution not proved optimal bounds the optimum only on its own
    // side, unless it is a basis that CPLEX finds both primal and dual
    // feasible, which makes it optimal and its value the dual one
    case( kLowPrecision ): {
     int solnmethod , solntype , pfeasind , dfeasind;
     if( ( probtype == CPXPROB_LP ) &&
         ( ! sol_info( & solnmethod , & solntype ,
                          & pfeasind , & dfeasind ) ) &&
         ( solntype == CPX_BASIC_SOLN ) && pfeasind && dfeasind ) {
      sol_objval( & lower_bound );
      lower_bound += constant_value;
      }
     else
      lower_bound = - Inf< OFValue >();
     break;
     }
    case( kOK ):
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     switch( probtype ) {
      case( CPXPROB_MILP ):
      case( CPXPROB_MIQP ):
      case( CPXPROB_FIXEDMILP ):
      case( CPXPROB_FIXEDMIQP ):
      case( CPXPROB_MIQCP ):
       // a search stopped before it has any bound has CPLEX's infinity
       if( sol_bestobjval( & lower_bound ) ||
           ( std::abs( lower_bound ) >= CPX_INFBOUND ) ) {
        lower_bound = -Inf< OFValue >();
        break;
        }
       lower_bound += constant_value;
       break;
      default:
       // for a continuous LP/QP at optimality the dual objective coincides
       // with the primal one, so the optimal value is a valid lower bound
       // for a minimization problem; a stopped solve has one only if
       // what it has is a dual feasible basis, whose value is that of a
       // dual solution
       if( sol_status != kOK ) {
        int solnmethod , solntype , pfeasind , dfeasind;
        if( sol_info( & solnmethod , & solntype , & pfeasind ,
                         & dfeasind ) || ( solntype != CPX_BASIC_SOLN ) ||
            ( ! dfeasind ) ) {
         lower_bound = -Inf< OFValue >();
         break;
         }
        }
       sol_objval( & lower_bound );
       lower_bound += constant_value;
      }
     break;

    case( kUnEval ):
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     if( f_callback_set ) {
      // The callback is set
      if( current_context() != nullptr ) {
        CPXcallbackgetinfodbl( current_context() , CPXCALLBACKINFO_BEST_BND ,
                               & lower_bound );

        lower_bound += constant_value;
        break;
      }
      else
        throw( std::runtime_error(
                   "CPXMILPSolver: could not determine current context "
                   "of callback function" ) );
     }
     else
      throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
                 "bounds of the problem during optimization" ) );

    default:
     // If Cplex does not state that an optimal solution has been found
     // then we do not have enough information to provide a "good" lower bound
     // (the problem may be unbounded and Cplex has not detected it yet).
     // Therefore, in this case, the lower bound should be -Inf.
     lower_bound = -Inf< OFValue >();
     break;
    }
   break;

  case( CPX_MAX ):  // Maximization problem - - - - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  lower_bound = Inf< OFValue >(); break;
    case( kInfeasible ): lower_bound = -Inf< OFValue >(); break;

    // if the algorithm has been stopped, the bound only exists if a
    // feasible solution has been generated
    // a solution not proved optimal still bounds its own side, if feasible
    case( kLowPrecision ):
     if( ! is_var_feasible() ) {
      lower_bound = - Inf< OFValue >();
      break;
      }
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     // a solve stopped with a solution bounds its side only if the solution
     // is feasible: that of an LP stopped by a limit of the dual simplex, as
     // the cutoff, is dual feasible and not primal feasible
     if( ( ! has_var_solution() ) || ( ! is_var_feasible() ) ) {
      lower_bound = -Inf< OFValue >();
      break;
      }

    case( kOK ):
     sol_objval( & lower_bound );
     lower_bound += constant_value;
     break;

    case( kUnEval ): 
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     if( f_callback_set ) {
      // The callback is set
      if( current_context() != nullptr ) {
        CPXcallbackgetinfodbl( current_context() , CPXCALLBACKINFO_BEST_SOL ,
                               & lower_bound );

        lower_bound += constant_value;
        break;
      }
      else
        throw( std::runtime_error(
                   "CPXMILPSolver: could not determine current context "
                   "of callback function" ) );
     }
     else
      throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
                 "bounds of the problem during optimization" ) );

    default:
     // Same as above
     lower_bound = -Inf< OFValue >();
     break;
    }
   break;

  default:
   throw( std::runtime_error(
              "CPXMILPSolver::get_lb: Objective type not yet defined" ) );
   break;
  }

 return( safe_bound_or( lower_bound , true ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue CPXMILPSolver::get_ub( void )
{
 OFValue upper_bound = 0;
 int probtype = CPXgetprobtype( env , lp );

 switch( CPXgetobjsen( env , lp ) ) {
  case( CPX_MIN ):  // Minimization problem - - - - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = -Inf< OFValue >(); break;
    case( kInfeasible ): upper_bound = Inf< OFValue >(); break;

    // if the algorithm has been stopped, the bound only exists if a
    // feasible solution has been generated
    // a solution not proved optimal still bounds its own side, if feasible
    case( kLowPrecision ):
     if( ! is_var_feasible() ) {
      upper_bound = Inf< OFValue >();
      break;
      }
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     // a solve stopped with a solution bounds its side only if the solution
     // is feasible: that of an LP stopped by a limit of the dual simplex, as
     // the cutoff, is dual feasible and not primal feasible
     if( ( ! has_var_solution() ) || ( ! is_var_feasible() ) ) {
      upper_bound = Inf< OFValue >();
      break;
      }

    case( kOK ):
     sol_objval( & upper_bound );
     upper_bound += constant_value;
     break;

    case( kUnEval ):
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     if( f_callback_set ) {
      // The callback is set
      if( current_context() != nullptr ) {
        CPXcallbackgetinfodbl( current_context() , CPXCALLBACKINFO_BEST_SOL ,
                               & upper_bound );

        upper_bound += constant_value;
        break;
      }
      else
        throw( std::runtime_error(
                   "CPXMILPSolver: could not determine current context "
                   "of callback function" ) );
     }
     else
      throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
                 "bounds of the problem during optimization" ) );

    default:
     // If Cplex does not state that an optimal solution has been found
     // then we do not have enough information to provide a "good" upper bound
     // (the problem may be unbounded and Cplex has not detected it yet).
     // Therefore, in this case, the upper bound should be +Inf.
     upper_bound = Inf< OFValue >();
     break;
    }
   break;

  case( CPX_MAX ):  // Maximization problem - - - - - - - - - - - - - - - - - -
   switch( sol_status ) {
    case( kUnbounded ):  upper_bound = Inf< OFValue >(); break;
    case( kInfeasible ): upper_bound = -Inf< OFValue >(); break;

    // a solution not proved optimal bounds the optimum only on its own
    // side, unless it is a basis that CPLEX finds both primal and dual
    // feasible, which makes it optimal and its value the dual one
    case( kLowPrecision ): {
     int solnmethod , solntype , pfeasind , dfeasind;
     if( ( probtype == CPXPROB_LP ) &&
         ( ! sol_info( & solnmethod , & solntype ,
                          & pfeasind , & dfeasind ) ) &&
         ( solntype == CPX_BASIC_SOLN ) && pfeasind && dfeasind ) {
      sol_objval( & upper_bound );
      upper_bound += constant_value;
      }
     else
      upper_bound = Inf< OFValue >();
     break;
     }
    case( kOK ):
    case( kStopIter ):
    case( kCutOff ):
    case( kStopTime ):
     switch( probtype ) {
      case( CPXPROB_MILP ):
      case( CPXPROB_MIQP ):
      case( CPXPROB_FIXEDMILP ):
      case( CPXPROB_FIXEDMIQP ):
      case( CPXPROB_MIQCP ):
       // a search stopped before it has any bound has CPLEX's infinity
       if( sol_bestobjval( & upper_bound ) ||
           ( std::abs( upper_bound ) >= CPX_INFBOUND ) ) {
        upper_bound = Inf< OFValue >();
        break;
        }
       upper_bound += constant_value;
       break;
      default:
       // for a continuous LP/QP at optimality the dual objective coincides
       // with the primal one, so the optimal value is a valid upper bound
       // for a maximization problem; a stopped solve has one only if
       // what it has is a dual feasible basis, whose value is that of a
       // dual solution
       if( sol_status != kOK ) {
        int solnmethod , solntype , pfeasind , dfeasind;
        if( sol_info( & solnmethod , & solntype , & pfeasind ,
                         & dfeasind ) || ( solntype != CPX_BASIC_SOLN ) ||
            ( ! dfeasind ) ) {
         upper_bound = Inf< OFValue >();
         break;
         }
        }
       sol_objval( & upper_bound );
       upper_bound += constant_value;
      }
     break;

    case( kUnEval ):
    /* It is possible that during the execution of a callback we would like
     * to retrieve the bounds of the solution. */
     if( f_callback_set ) {
      // The callback is set
      if( current_context() != nullptr ) {
        CPXcallbackgetinfodbl( current_context() , CPXCALLBACKINFO_BEST_BND ,
                               & upper_bound );

        upper_bound += constant_value;
        break;
      }
      else
        throw( std::runtime_error(
                   "CPXMILPSolver: could not determine current context "
                   "of callback function" ) );
     }
     else
      throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
                 "bounds of the problem during optimization" ) );

    default:
     // Same as above
     upper_bound = Inf< OFValue >();
     break;
    }
   break;

   // Sense not defined
 default:
  throw( std::runtime_error(
             "CPXMILPSolver::get_ub: Objective type not yet defined" ) );
 }

 return( safe_bound_or( upper_bound , false ) );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::new_var_solution( void )
{
 if( f_pool_next < 0 ) {  // the order of the pool, once per solve
  f_pool_next = 0;
  switch( CPXgetprobtype( env , lp ) ) {
   case( CPXPROB_MILP ):
   case( CPXPROB_MIQP ):
   case( CPXPROB_MIQCP ):
    break;
   default:
    return( false );  // only a MIP has a pool
   }

  const int n = CPXgetnumcols( env , lp );
  const int ns = CPXgetsolnpoolnumsolns( env , lp );
  std::vector< double > inc_x( n ) , xi( n );
  if( ( ns <= 0 ) || ( n && CPXgetx( env , lp , inc_x.data() , 0 , n - 1 ) ) )
   return( false );

  // the objective, by which the value of each solution is computed on its
  // x: CPLEX gives with a solution of the pool of a MIQP a value that may
  // be that of another point
  std::vector< double > obj( n );
  double offset = 0;
  if( ( n && CPXgetobj( env , lp , obj.data() , 0 , n - 1 ) ) ||
      CPXgetobjoffset( env , lp , & offset ) )
   return( false );
  std::vector< int > qbeg( n + 1 , 0 ) , qind;
  std::vector< double > qval;
  if( n && ( CPXgetnumquad( env , lp ) > 0 ) ) {
   int nz = 0 , surplus = 0;
   CPXgetquad( env , lp , & nz , qbeg.data() , nullptr , nullptr , 0 ,
               & surplus , 0 , n - 1 );
   qind.resize( - surplus );
   qval.resize( - surplus );
   if( CPXgetquad( env , lp , & nz , qbeg.data() , qind.data() ,
                   qval.data() , - surplus , & surplus , 0 , n - 1 ) )
    return( false );
   qbeg[ n ] = nz;
   }
  // c' x + x' Q x / 2, Q being the whole symmetric matrix
  const auto value = [ & ]( const std::vector< double > & x ) {
   double v = offset;
   for( int j = 0 ; j < n ; ++j ) {
    v += obj[ j ] * x[ j ];
    for( int k = qbeg[ j ] ; k < qbeg[ j + 1 ] ; ++k )
     v += qval[ k ] * x[ j ] * x[ qind[ k ] ] / 2;
    }
   return( v );
   };

  // the incumbent, which get_var_solution() gives first, is in the pool
  // as well, and a solution may be there twice: an x already seen is left
  // out
  std::vector< std::vector< double > > seen( 1 , inc_x );
  std::vector< std::pair< double , int > > vi;
  for( int i = 0 ; i < ns ; ++i ) {
   if( n && CPXgetsolnpoolx( env , lp , i , xi.data() , 0 , n - 1 ) )
    continue;
   if( std::find( seen.begin() , seen.end() , xi ) != seen.end() )
    continue;
   seen.push_back( xi );
   vi.emplace_back( value( xi ) , i );
   }

  // the better ones first
  const bool max = CPXgetobjsen( env , lp ) == CPX_MAX;
  std::stable_sort( vi.begin() , vi.end() ,
		    [ max ]( const auto & a , const auto & b ) {
		     return( max ? a.first > b.first : a.first < b.first );
		     } );
  for( auto & el : vi ) {
   f_pool_order.push_back( el.second );
   f_pool_vals.push_back( el.first );
   }
  }

 if( std::size_t( f_pool_next ) >= f_pool_order.size() )
  return( false );

 f_pool_sol = f_pool_order[ f_pool_next++ ];
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::has_var_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 int solnmethod, solntype, pfeasind, dfeasind;
 int status = sol_info( & solnmethod , & solntype ,
                           & pfeasind , & dfeasind );
 if( status )
  throw( std::runtime_error(
             "CPXMILPSolver::has_var_solution: "
             "an error occurred in CPXsolninfo()" ) );

 switch( solntype ) {
  case( CPX_BASIC_SOLN ):    // The problem has a simplex basis
  case( CPX_NONBASIC_SOLN ): // Primal and dual solution but no basis
  case( CPX_PRIMAL_SOLN ):   // Primal solution but no dual solution
   return( true );
   // case( CPX_NO_SOLN ):   No solution
  }

 return( false );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::is_var_feasible( void )
{
 int solnmethod , solntype , pfeasind , dfeasind;
 if( sol_info( & solnmethod , & solntype ,
                  & pfeasind , & dfeasind ) )
  throw( std::runtime_error(
             "CPXMILPSolver::is_var_feasible: "
             "an error occurred in CPXsolninfo()" ) );

 return( bool( pfeasind ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue CPXMILPSolver::get_var_value( void )
{
 switch( CPXgetobjsen( env , lp ) ) {
  case( CPX_MIN ): return( get_ub() );
  case( CPX_MAX ): return( get_lb() );
  default:
   throw( std::runtime_error(
              "CPXMILPSolver::get_var_value: "
              "Objective type not yet defined" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::get_col_solution( std::vector< double > & x )
{
 PhaseTimer timer( *this , ePhaseSolution );
 x.assign( numcols , 0 );
 if( ( numcols > 0 ) && cur_x( x.data() , 0 , numcols - 1 ) )
  throw( std::runtime_error(
             "CPXMILPSolver::get_col_solution: "
             "unable to get the solution with CPXgetx()" ) );

 // the auxiliary columns of the quadratic rows are reserved ones
 zero_backend_cols( x );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::get_var_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 std::vector< double > x;
 get_col_solution( x );
 MILPSolver::write_var_solution( x , solc );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::has_var_direction( void )
{
  int sol_status = sol_stat();
  
  if( sol_status != CPX_STAT_UNBOUNDED )
    return( false );
  else
    return( true );
}

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::get_var_direction( Configuration * dirc )
{
 std::vector< double > x( numcols, 0 );
 if( numquadrows > 0 )
  // dual ray is available only for LP models
  throw( std::runtime_error(
             "CPXMILPSolver::get_dual_direction: "
             "Dual ray in CPLEX is available only for linear models" ) );
 else {
  if( CPXgetray( env , lp , x.data() ) )
    throw( std::runtime_error(
               "CPXMILPSolver::get_dual_direction: "
               "unable to get the dual ray with CPXgetray()" ) );
 }

 MILPSolver::write_var_solution( x , dirc );
}

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::has_dual_solution( void )
{
 if( stopped_on_inverted_rows() )  // [see MILPSolver::compute()]
  return( false );
 int solnmethod , solntype , pfeasind , dfeasind;
 if( sol_info( & solnmethod , & solntype ,
		  & pfeasind , & dfeasind ) )
  throw( std::runtime_error(
             "CPXMILPSolver::has_dual_solution: "
             "an error occurred in CPXsolninfo()" ) );

 switch( solntype ) {
  case( CPX_BASIC_SOLN ):    // The problem has a simplex basis
  case( CPX_NONBASIC_SOLN ): // Primal and dual solution but no basis
   return( true );
   // case( CPX_PRIMAL_SOLN ):   Primal solution but no dual solution
   // case( CPX_NO_SOLN ):       No solution
  }

 return( false );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::is_dual_feasible( void )
{
 int solnmethod , solntype , pfeasind , dfeasind;
 if( sol_info( & solnmethod , & solntype ,
		  & pfeasind , & dfeasind ) )
  throw( std::runtime_error(
             "CPXMILPSolver::is_dual_feasible: "
             "an error occurred in CPXsolninfo()" ) );

 return( bool( dfeasind ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::get_dual_solution( Configuration * solc )
{
 PhaseTimer timer( *this , ePhaseSolution );
 // Number of quadratic constraints with linear part null.
 // They have been simply added like x^T Q x <= q_0 and so 
 // there is no dual value available with CPXgetpi (only for
 // linear constraints).
 const int nq_linnull = cpx_qrows_nolin.size();
 
 std::vector< double > pi_cpx( numrows - nq_linnull , 0 );
 std::vector< double > pi( numrows , 0 );
 std::vector< double > dj( numcols , 0 );

 /* Dual values for constraints */
 if( numrows > 0 )
  if( sol_pi( pi_cpx.data() , 0 , numrows - nq_linnull - 1 ) )
   throw( std::runtime_error(
              "CPXMILPSolver::get_dual_solution: "
              "unable to get dual values with CPXgetpi()" ) );

 // Now write all dual values for the rows.
 // Note that for a quadratic constraint we expect to don't have a dual value
 // with CPXgetpi(). However, this is true only for a quadratic constraint
 // with linear part empty. Otherwise [see cpx_quad_var_aux] we also build a
 // linear constraint (for which a dual value is available).
 int count_pi = 0;
 if( numquadrows == 0 ) {
  // Simple linear model
  pi = pi_cpx;
 }
 else{
  // We need to evaluate dual values for quadratic constraint as explained in
  // "Accessing dual values and reduced costs of QCP solutions" of the
  // manual of CPLEX
  std::vector< double > x_q( numcols , 0 );
  if( ( numcols > 0 ) && sol_x( x_q.data() , 0 , numcols - 1 ) )
    throw( std::runtime_error(
               "CPXMILPSolver: unable to get the solution with "
               "CPXgetx() in QCP" ) );
  
  for( int i = 0 ; i < numrows ; ++i ) {
    if( ! is_quad_row( i ) ) {
      // Simple Linear Constraint
      pi[ i ] = pi_cpx[ count_pi ];
      count_pi++;
    }
    else if( cpx_quad_var_aux[ i ] != -1 ) {
      // Quadratic Constraint with a linear part: it is q x + v <= q_0 with
      // v >= x^T Q x, and the dual of the linear row is that of the row
      pi[ i ] = pi_cpx[ count_pi ];
      count_pi++;
    }
    else {
      // Quadratic Constraint with no linear part: CPXgetpi() has no row
      // for it, the dual is recovered from its dual slack
      pi[ i ] = evaluate_dual_qcon( i , x_q );
    }   
  }
 }
 
 /* Dual values for variables: those of the auxiliary columns, which are
  * reserved ones, are not read by write_dual_solution() */
 if( ( numcols > 0 ) && sol_dj( dj.data() , 0 , numcols - 1 ) )
  throw( std::runtime_error(
             "CPXMILPSolver::get_dual_solution: "
             "unable to get reduced costs with CPXgetdj()" ) );

 // Call the method of the base class
 MILPSolver::write_dual_solution( pi , dj , solc );
}

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::has_dual_direction( void )
{
 // CPLEX gives no Farkas certificate of a problem with quadratic rows, and
 // asking for one writes an error in its log
 if( numquadrows > 0 )
  return( false );

 return( ! dual_farkas() );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::get_dual_direction( Configuration * dirc )
{
 std::vector< double > dj( numcols , 0 );

 // CPXdualfarkas gives a Farkas certificate y so that:
 // y' * A * x >= y' * b
 //   If it is a <= constraint then y[ i ] <= 0 holds;
 //   If it is a >= constraint then y[ i ] >= 0 holds.

 // read once for has_dual_direction() too [see dual_farkas()]
 if( dual_farkas() )
  throw( std::runtime_error(
             "CPXMILPSolver::get_dual_direction: "
             "an error occurred in CPXdualfarkas()" ) );
 const auto & y = f_farkas_y;

 // the second output of CPXdualfarkas is the value the dual objective takes
 // along the certificate, in the sign convention of y, which here is the one
 // of CPXgetpi and is therefore left alone: for min 0 s.t. x >= 2 , x <= -3
 // with x free, y is ( 1 , -1 ) and the value is 5 = y' b, the same number
 // Gurobi reports once its own y is flipped
 // [see MILPSolver::f_dual_direction_value]
 f_dual_direction_value = f_farkas_proof;

 // CPXdjfrompi computes reduced costs from dual values
 // dj = c - A'y

 if( CPXdjfrompi( env , lp , y.data() , dj.data() ) )
  throw( std::runtime_error(
             "CPXMILPSolver::get_dual_direction: "
             "an error occurred in CPXdjfrompi()" ) );

 // the multipliers of the columns are - A' y, the ray of the homogeneous
 // system, and what CPXdjfrompi() gives is c - A' y, so the objective is
 // taken back out
 {
  std::vector< double > cobj( numcols , 0 );
  if( CPXgetobj( env , lp , cobj.data() , 0 , numcols - 1 ) )
   throw( std::runtime_error(
              "CPXMILPSolver::get_dual_direction: "
              "an error occurred in CPXgetobj()" ) );
  for( int j = 0 ; j < numcols ; ++j )
   dj[ j ] -= cobj[ j ];
  }

 // Call the method of the base class
 MILPSolver::write_dual_solution( y , dj , dirc , true );
}

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::write_lp( const std::string & filename )
{
 CPXwriteprob( env , lp , filename.c_str() , "LP" );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::cpx_index_of_linear_constraint(
                                         const FRowConstraint * con ) const
{
 auto idx = index_of_constraint( con );
 if( idx == Inf< int >() )
  return( idx );

 bool is_qcp = ( numquadrows > 0 );

 if( ! is_qcp ) {
  // Simple Linear Problem
  return( idx );
 }
 else{
  // Check if we are actually asking the index of a linear constraint
  if( is_quad_row( idx ) )
    throw( std::runtime_error(
               "CPXMILPSolver::cpx_index_of_linear_constraint: "
               "tried to retrieve index of quadratic constraint "
      "with cpx_index_of_linear_constraint() method." ) );

  // a quadratic row with a linear part has a linear row in CPLEX too [see
  // load_problem()], so only those with none are skipped
  return( cpx_linear_row( idx ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

void CPXMILPSolver::var_modification( const VariableMod * mod )
{
 bool was_mip = int_vars > 0;  // was a MIP before the change

 // call the method of MILPSolver to update dictionaries (and int_vars)
 MILPSolver::var_modification( mod );

 bool is_mip = int_vars > 0;  // is a MIP after the change

 auto var = static_cast< const ColVariable * >( mod->variable() );
 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the Variable is not (yet) there (?)
  return;                   // nothing to do
 std::array< int , 2 > indices = { idx , idx };

 // react to changes in the integrality - - - - - - - - - - - - - - - - - - -
 if( ColVariable::is_integer( mod->old_state() ) !=
     ColVariable::is_integer( mod->new_state() ) ) {

  // construct new variable type
  char new_ctype;
  if( var->is_integer() && ( ! relax_int_vars ) ) {
   if( var->is_unitary() && var->is_positive() )
    new_ctype = 'B'; // Binary
   else
    new_ctype = 'I'; // Integer
   }
  else
   new_ctype = 'C';  // Continuous

  if( is_mip )    // it is a MIP
   if( was_mip )  // but it already was so, update only the one variable
    CPXchgctype( env , lp , 1 , indices.data() , & new_ctype );
   else {         // it was not a MIP
    // the first integer variable is added
    // all ctype values must be [ re ]added to the problem
    switch( CPXgetprobtype( env, lp ) ) {
     case( CPXPROB_LP ): CPXchgprobtype( env , lp , CPXPROB_MILP ); break;
     case( CPXPROB_QP ): CPXchgprobtype( env , lp , CPXPROB_MIQP ); break;
     case( CPXPROB_QCP ): CPXchgprobtype( env , lp , CPXPROB_MIQCP ); break;
     default:
      throw( std::runtime_error(
                 "CPXMILPSolver::var_modification: "
                 "wrong CPLEX problem type" ) );
     }

    // all variables are continuous
    std::vector< char > ctype( numcols , 'C' );
    ctype[ idx ] = new_ctype;  // save the one that just became binary
    CPXcopyctype( env , lp , ctype.data() );
    }
  else              // it is not a MIP
   if( was_mip ) {  // but was so
    // the last integer variable was removed, remove all ctype values
    switch( CPXgetprobtype( env , lp ) ) {
     case( CPXPROB_LP ):
     case( CPXPROB_QP ):
     case( CPXPROB_QCP ):  break;
     case( CPXPROB_MILP ):
     case( CPXPROB_FIXEDMILP ): CPXchgprobtype( env , lp , CPXPROB_LP ); break;
     case( CPXPROB_MIQP ):
     case( CPXPROB_FIXEDMIQP ): CPXchgprobtype( env , lp , CPXPROB_QP ); break;
     case( CPXPROB_MIQCP ): CPXchgprobtype( env , lp , CPXPROB_QCP ); break;
     default:
      throw( std::runtime_error(
                 "CPXMILPSolver::var_modification: "
                 "wrong CPLEX problem type" ) );
     }
    // else do nothing, the problem stays continuous; besides this should
    // never happen as the variable type has changed
    }
  }   // end( if( new integrality != old integrality ) )

 // react to fix / unfix- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( Variable::is_fixed( mod->old_state() ) !=
     Variable::is_fixed( mod->new_state() ) ) {
  if( Variable::is_fixed( mod->new_state() ) ) {  // fix the variable
    static std::array< char , 1 > lu = { 'B' };
    std::array< double , 1 > bd = { var->get_value() };
    CPXchgbds( env , lp , 1 , indices.data() , lu.data() , bd.data() );
    }
   else {                                         // un fix the variable
    static std::array< char , 2 > lu = { 'L' , 'U' };
    auto bd = CPXMILPSolver::get_problem_bounds( *var );
    CPXchgbds( env , lp , 2 , indices.data() , lu.data() , bd.data() );
    }
  }
 }  // end( CPXMILPSolver::var_modification )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::objective_modification( const ObjectiveMod * mod )
{
 // call the method of MILPSolver to update sense direction
 MILPSolver::objective_modification( mod );

 /* ObjectiveMod class does not include any modification types except
  * for eSetMin and eSetMax.
  * To change OF coefficents, a FunctionMod must be used. */

 switch( mod->type() ) {
  case( ObjectiveMod::eSetMin ): CPXchgobjsen( env , lp , CPX_MIN ); break;
  case( ObjectiveMod::eSetMax ): CPXchgobjsen( env , lp , CPX_MAX ); break;
  default:
   throw( std::invalid_argument(
              "CPXMILPSolver::objective_modification: "
              "invalid type of ObjectiveMod" ) );
  }
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::const_modification( const ConstraintMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::const_modification( mod );

 /* To change the coefficents, a FunctionMod must be used. */

 auto * con = memo_cast< FRowConstraint * >( mod->constraint() );
 if( ! con )  // this should not happen
  return;     // but in case, nothing to do

 int index = cpx_index_of_linear_constraint( con );
 if( index == Inf< int >() )  // the FRowConstraint is not (yet?) there
  return;                     // nothing to do
 char sense;
 double rhs;
 double rngval;

 RowConstraint::RHSValue con_lhs = NAN;
 RowConstraint::RHSValue con_rhs = NAN;

 switch( mod->type() ) {
  case( ConstraintMod::eRelaxConst ):
   // In order to relax the constraint all we do is transform it
   // into an inequality (<=) with RHS equal to infinity

   sense = 'L';
   rhs = CPX_INFBOUND;
   CPXchgsense( env , lp , 1 , & index , & sense );
   CPXchgrhs( env , lp , 1 , & index , & rhs );
   break;

  case( ConstraintMod::eEnforceConst ):
  case( RowConstraintMod::eChgLHS ):
  case( RowConstraintMod::eChgRHS ):
  case( RowConstraintMod::eChgBTS ):
   // In order to enforce a relaxed constraint all we need to do is
   // reverse the process of relaxing it, by changing the sense and
   // the rhs back to the original form of the constraint
   // Moreover, for the way the LP vectors are built, handling
   // LHS/RHS/BTS cases separately is not worth it.

   con_lhs = con->get_lhs();
   con_rhs = con->get_rhs();

   if( con_lhs > con_rhs ) {
    // inverted sides: the ranged row of CPLEX would swap them, so the row
    // is a feasible equality at its rhs, and MILPSolver::compute() answers
    // kInfeasible on its own [see MILPSolver::track_inverted_row()]
    sense = 'E';
    rhs = con_rhs;
    CPXchgrhs( env , lp , 1 , & index , & rhs );
    CPXchgsense( env , lp , 1 , & index , & sense );
    break;
    }

   if( con_lhs == con_rhs ) {
    sense = 'E';
    rhs = con_rhs;
    }
   else
    if( con_lhs == -Inf< double >() ) {
     sense = 'L';
     rhs = con_rhs;
     }
    else
     if( con_rhs == Inf< double >() ) {
      sense = 'G';
      rhs = con_lhs;
      }
     else {
      sense = 'R';
      rhs = con_lhs;
      rngval = con_rhs - con_lhs;
      }

   // a row with both sides infinite (e.g., a lower bound just removed from
   // a row with no upper bound) is 'L' with an infinite right-hand side,
   // which CPLEX only takes as CPX_INFBOUND
   rhs = cpx_bound( rhs );
   CPXchgrhs( env , lp , 1 , & index , & rhs );
   CPXchgsense( env , lp , 1 , & index , & sense );
   if( sense == 'R' )
    CPXchgrngval( env , lp , 1 , & index , & rngval );
   break;

  default:
   throw( std::invalid_argument(
              "CPXMILPSolver::const_modification: "
              "invalid type of ConstraintMod" ) );
  }
 }  // end( CPXMILPSolver::const_modification )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::bound_modification( const OneVarConstraintMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::bound_modification( mod );

 /* One ColVariable can have more active OneVarConstraints, so each time we
  * modify one of them we have to check if LHS and RHS of the Variable
  * actually change (as they may not). */

 static std::array< char , 2 > lu = { 'L' , 'U' };

 auto con = static_cast< OneVarConstraint * >( mod->constraint() );
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 // fixed variables are implemented in CPXMILPSolver by changing the bounds;
 // therefore, actual changes of the bounds are ignored here. note that we
 // are assuming the new bounds do not make the fixed value of the variable
 // unfeasible, as this would make the whole problem unfeasible
 if( var->is_fixed() )
  return;

 auto vi = index_of_variable( var );
 if( vi == Inf< int >() )  // the ColVariable has been removed
  return;                  // is strange, but there is nothing to do

 std::array< int , 2 > ind = { vi , vi };

 switch( mod->type() ) {

  case( RowConstraintMod::eChgLHS ): {
   std::array< double , 1 > bd = { CPXMILPSolver::get_problem_lb( *var ) };
   CPXchgbds( env , lp , 1 , ind.data() , lu.data() , bd.data() );
   break;
   }

  case( RowConstraintMod::eChgRHS ): {
   std::array< double , 1 > bd = { CPXMILPSolver::get_problem_ub( *var ) };
   CPXchgbds( env , lp , 1 , ind.data() , lu.data() + 1 , bd.data() );
   break;
   }

  case( RowConstraintMod::eChgBTS ): {
   auto bd = CPXMILPSolver::get_problem_bounds( *var );
   CPXchgbds( env , lp , 2 , ind.data() , lu.data() , bd.data() );
   break;
   }

  default:
   throw( std::invalid_argument(
              "CPXMILPSolver::bound_modification: "
              "invalid type of OneVarConstraintMod" ) );
  }
 }  // end( CPXMILPSolver::bound_modification )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::write_col_bounds( const ColVariable & var )
{
 static std::array< char , 2 > lu = { 'L' , 'U' };

 auto vi = index_of_variable( & var );
 if( vi == Inf< int >() )
  return( false );
 if( var.is_fixed() )  // the fixed value wins [see var_modification()]
  return( true );
 std::array< int , 2 > ind = { vi , vi };
 auto bd = CPXMILPSolver::get_problem_bounds( var );
 CPXchgbds( env , lp , 2 , ind.data() , lu.data() , bd.data() );
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::add_columns( const std::vector< Variable * > & vars ,
                                 const GroupModification * gmod )
{
 // the entries are read before anything is written, so that a group that
 // turns out not to be a plain column can still be handed back to the
 // one-by-one path [see MILPSolver::read_column_group()]
 std::vector< const FRowConstraint * > econs;
 std::vector< Index > evars;
 std::vector< double > evals;
 std::vector< double > cost;

 if( ! read_column_group( vars , gmod , econs , evars , evals , cost ) )
  return( false );

 // the columns themselves, each born empty with its bounds, its type and
 // its cost, all in one call
 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 add_dynamic_variables( cvars , cost );
 std::vector< int > vidx( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  vidx[ i ] = index_of_variable( cvars[ i ] );

 // the entries of all the columns together, in one call
 std::vector< int > rows , cols;
 std::vector< double > vals;
 rows.reserve( econs.size() );
 cols.reserve( econs.size() );
 vals.reserve( econs.size() );

 for( Index e = 0 ; e < econs.size() ; ++e ) {
  auto row = cpx_index_of_linear_constraint( econs[ e ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there, which is
   continue;                  // what the handler does with it one by one

  rows.push_back( row );
  cols.push_back( vidx[ evars[ e ] ] );
  vals.push_back( evals[ e ] );
  }

 if( ! rows.empty() )
  CPXchgcoeflist( env , lp , rows.size() , rows.data() , cols.data() ,
                  vals.data() );

 return( true );

 }  // end( CPXMILPSolver::add_columns )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::remove_columns( const std::vector< Variable * > & vars ,
                                    const GroupModification * gmod )
{
 // deleting the column takes its coefficients away with it, so not one of
 // the rows it appears in is touched
 std::vector< const ColVariable * > cvars( vars.size() );
 for( Index i = 0 ; i < vars.size() ; ++i )
  cvars[ i ] = static_cast< const ColVariable * >( vars[ i ] );
 remove_dynamic_variables( cvars );

 return( true );

 }  // end( CPXMILPSolver::remove_columns )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::change_coefficients(
                          const std::vector< const FunctionMod * > & mods )
{
 // nothing is written until the whole group has been read, so that a group
 // that turns out not to be a plain change of coefficients can still be
 // handed back to the one-by-one path
 std::vector< int > rows , cols;
 std::vector< double > vals;

 // the costs, where a change is a delta on what the column has
 std::vector< int > ocols;
 std::vector< double > odeltas;

 for( auto mod : mods ) {
  auto modl = memo_cast< const C05FunctionModLin * >( mod );
  if( ! modl )
   return( false );

  auto lf = memo_cast< const LinearFunction * >( mod->function() );
  if( ! lf )
   return( false );

  auto modlr = memo_cast< const C05FunctionModLinRngd * >( modl );
  auto modls = memo_cast< const C05FunctionModLinSbst * >( modl );
  if( ( ! modlr ) && ( ! modls ) )
   return( false );

  auto obs = lf->get_Observer();

  if( auto con = memo_cast< const FRowConstraint * >( obs ) ) {
   auto row = cpx_index_of_linear_constraint( con );
   if( row == Inf< int >() )  // the Constraint is not (yet?) there, which is
    continue;                 // what the handler does with it one by one

   Subset idxs = modlr ? lf->map_index( modl->vars() , modlr->range() )
                      : lf->map_index( modl->vars() , modls->subset() );
   auto & cp = lf->get_v_var();
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i )
    if( auto idx = idxs[ i ] ; idx < Inf< Index >() ) {
     auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
     rows.push_back( row );
     cols.push_back( index_of_variable( var ) );
     vals.push_back( cp[ idx ].second *
                     constraints_weight( cp[ idx ].first , con ) );
     }

   continue;
   }

  if( memo_cast< const Objective * >( obs ) ) {
   // Objective deltas describe the state at issuance, even if a later
   // queued modification has already removed the Variable from the Function.
   const double w = objective_weight( lf );  // as one by one
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );
    if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
     ocols.push_back( idx );
     odeltas.push_back( w * modl->delta()[ i ] );
     }
    }

   continue;
   }

  return( false );  // a Function of something this Solver does not have
  }

 if( ! rows.empty() ) {
  // CPLEX wants each ( row , column ) once, and an entry the group changes
  // more than once keeps the value written last, as one by one
  std::vector< int > ord( rows.size() );
  std::iota( ord.begin() , ord.end() , 0 );
  std::stable_sort( ord.begin() , ord.end() , [ & ]( int a , int b ) {
   return( ( rows[ a ] < rows[ b ] ) ||
           ( ( rows[ a ] == rows[ b ] ) && ( cols[ a ] < cols[ b ] ) ) );
   } );
  std::vector< int > r , c;
  std::vector< double > v;
  r.reserve( ord.size() );
  c.reserve( ord.size() );
  v.reserve( ord.size() );
  for( auto i : ord )
   if( ( ! r.empty() ) && ( r.back() == rows[ i ] ) &&
       ( c.back() == cols[ i ] ) )
    v.back() = vals[ i ];  // a later one in the group
   else {
    r.push_back( rows[ i ] );
    c.push_back( cols[ i ] );
    v.push_back( vals[ i ] );
    }
  CPXchgcoeflist( env , lp , r.size() , r.data() , c.data() , v.data() );
  }

 if( ! ocols.empty() ) {
  // the old costs are read together, once for each column, and the deltas
  // of a column the group touches more than once are summed in the order of
  // the group: the result is the one the Modification give one at a time,
  // where each of them reads back what the previous one has written
  std::vector< int > ord( ocols.size() );
  std::iota( ord.begin() , ord.end() , 0 );
  std::stable_sort( ord.begin() , ord.end() , [ & ocols ]( int a , int b ) {
   return( ocols[ a ] < ocols[ b ] );
   } );

  std::vector< int > oidx;
  oidx.reserve( ord.size() );
  for( auto i : ord )
   if( oidx.empty() || ( oidx.back() != ocols[ i ] ) )
    oidx.push_back( ocols[ i ] );

  auto oval = get_obj_coefficients( oidx );
  for( std::size_t p = 0 , j = 0 ; p < ord.size() ; ++p ) {
   if( ocols[ ord[ p ] ] != oidx[ j ] )
    ++j;
   oval[ j ] += odeltas[ ord[ p ] ];
   }

  CPXchgobj( env , lp , oidx.size() , oidx.data() , oval.data() );
  }

 return( true );

 }  // end( CPXMILPSolver::change_coefficients )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::change_variables(
                          const std::vector< const VariableMod * > & mods )
{
 // a change of integrality is one call per column anyway, and it has to be
 // executed in the order it comes with the fixings: the batch is refused
 for( auto mod : mods )
  if( ColVariable::is_integer( mod->old_state() ) !=
      ColVariable::is_integer( mod->new_state() ) )
   return( false );

 // a column named twice keeps the last state, exactly as it does when the
 // Modification arrive one by one: CPXchgbds() is not told which of two
 // entries with the same index wins, hence it gets only one
 std::map< int , std::array< double , 2 > > bnds;

 for( auto mod : mods ) {
  // the bookkeeping of the base class is the same it does one by one
  MILPSolver::var_modification( mod );

  if( Variable::is_fixed( mod->old_state() ) ==
      Variable::is_fixed( mod->new_state() ) )
   continue;  // nothing that reaches the model

  auto var = static_cast< const ColVariable * >( mod->variable() );
  auto vi = index_of_variable( var );
  if( vi == Inf< int >() )  // the Variable is not (yet) there
   continue;

  if( Variable::is_fixed( mod->new_state() ) )  // fix it at its value
   bnds[ vi ] = { var->get_value() , var->get_value() };
  else                                          // give its bounds back
   bnds[ vi ] = CPXMILPSolver::get_problem_bounds( *var );
  }

 if( bnds.empty() )
  return( true );

 std::vector< int > idxs;
 std::vector< char > lu;
 std::vector< double > bds;
 idxs.reserve( 2 * bnds.size() );
 lu.reserve( 2 * bnds.size() );
 bds.reserve( 2 * bnds.size() );
 for( const auto & el : bnds ) {
  idxs.push_back( el.first );
  lu.push_back( 'L' );
  bds.push_back( el.second[ 0 ] );
  idxs.push_back( el.first );
  lu.push_back( 'U' );
  bds.push_back( el.second[ 1 ] );
  }

 CPXchgbds( env , lp , idxs.size() , idxs.data() , lu.data() , bds.data() );

 return( true );

 }  // end( CPXMILPSolver::change_variables )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::change_bounds(
                   const std::vector< const OneVarConstraintMod * > & mods )
{
 std::vector< int > idxs;
 std::vector< char > lu;
 std::vector< double > bds;

 for( auto mod : mods ) {
  auto con = static_cast< OneVarConstraint * >( mod->constraint() );
  auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
  if( ! var )  // this should never happen
   continue;   // but in case, there is nothing to do

  // a fixed Variable has its bounds used to fix it, so a change of the
  // bounds is ignored, exactly as it is one by one [see bound_modification()]
  if( var->is_fixed() )
   continue;

  auto vi = index_of_variable( var );
  if( vi == Inf< int >() )  // the ColVariable has been removed
   continue;

  switch( mod->type() ) {

   case( RowConstraintMod::eChgLHS ):
    idxs.push_back( vi );
    lu.push_back( 'L' );
    bds.push_back( CPXMILPSolver::get_problem_lb( *var ) );
    break;

   case( RowConstraintMod::eChgRHS ):
    idxs.push_back( vi );
    lu.push_back( 'U' );
    bds.push_back( CPXMILPSolver::get_problem_ub( *var ) );
    break;

   case( RowConstraintMod::eChgBTS ): {
    auto bd = CPXMILPSolver::get_problem_bounds( *var );
    idxs.push_back( vi );
    lu.push_back( 'L' );
    bds.push_back( bd[ 0 ] );
    idxs.push_back( vi );
    lu.push_back( 'U' );
    bds.push_back( bd[ 1 ] );
    break;
    }

   default:  // nothing has been written yet, so the group can still be
    return( false );  // taken apart and each of them throw on its own
   }
  }

 if( ! idxs.empty() )
  CPXchgbds( env , lp , idxs.size() , idxs.data() , lu.data() ,
             bds.data() );

 return( true );

 }  // end( CPXMILPSolver::change_bounds )

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::change_sides(
                      const std::vector< const RowConstraintMod * > & mods )
{
 std::vector< int > idxs , rngidx;
 std::vector< char > senses;
 std::vector< double > rhss , rngvals;

 // a row named twice gets one entry, which the sides it has now give:
 // CPLEX rejects a list with two entries of the same index when it checks
 // the data, and then nothing at all is changed
 std::unordered_set< int > seen;

 for( auto mod : mods ) {
  switch( mod->type() ) {
   case( RowConstraintMod::eChgLHS ):
   case( RowConstraintMod::eChgRHS ):
   case( RowConstraintMod::eChgBTS ):
    break;
   default:  // relaxing and enforcing a Constraint is not a side, and
    return( false );  // nothing has been written yet
   }

  auto con = memo_cast< FRowConstraint * >( mod->constraint() );
  if( ! con )  // this should not happen
   return( false );

  auto index = cpx_index_of_linear_constraint( con );
  if( index == Inf< int >() )  // the FRowConstraint is not (yet?) there,
   continue;                   // which is what the handler does one by one

  if( ! seen.insert( index ).second )  // already written
   continue;

  auto con_lhs = con->get_lhs();
  auto con_rhs = con->get_rhs();

  if( con_lhs > con_rhs ) {
   // inverted sides: the row is written as a feasible equality, compute()
   // answering kInfeasible on its own [see const_modification()]
   idxs.push_back( index );
   senses.push_back( 'E' );
   rhss.push_back( con_rhs );
   continue;
   }

  idxs.push_back( index );

  if( con_lhs == con_rhs ) {
   senses.push_back( 'E' );
   rhss.push_back( con_rhs );
   }
  else
   if( con_lhs == -Inf< double >() ) {
    senses.push_back( 'L' );
    rhss.push_back( cpx_bound( con_rhs ) );
    }
   else
    if( con_rhs == Inf< double >() ) {
     senses.push_back( 'G' );
     rhss.push_back( cpx_bound( con_lhs ) );
     }
    else {
     senses.push_back( 'R' );
     rhss.push_back( con_lhs );
     rngidx.push_back( index );
     rngvals.push_back( con_rhs - con_lhs );
     }
  }

 if( ! idxs.empty() ) {
  CPXchgrhs( env , lp , idxs.size() , idxs.data() , rhss.data() );
  CPXchgsense( env , lp , idxs.size() , idxs.data() , senses.data() );
  }

 if( ! rngidx.empty() )
  CPXchgrngval( env , lp , rngidx.size() , rngidx.data() , rngvals.data() );

 return( true );

 }  // end( CPXMILPSolver::change_sides )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::objective_function_modification( const FunctionMod * mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::objective_function_modification( mod );

 auto f = mod->function();
 const double w = objective_weight( f );

 // C05FunctionModLin - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto modl = memo_cast< const C05FunctionModLin * >( mod ) ) {

  if( memo_cast< const LinearFunction * >( f ) ) {
   // Linear objective function

   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
                "CPXMILPSolver: unknown type of C05FunctionModLinRngd" ) );

   std::vector< double > nval;
   std::vector< int > cidx;
   nval.reserve( modl->vars().size() );
   cidx.reserve( modl->vars().size() );

   // Apply every delta in queue order to the coefficient stored in CPLEX.
   // Current Function membership may already reflect a later removal, so it
   // must not be used to skip a delta that precedes that removal.
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );

    if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() ) {
     cidx.push_back( vidx );
     nval.push_back( w * modl->delta()[ i ] );
     }
    }

   if( cidx.empty() )
    return;

   // the old coefficients, all read before any is written
   auto oldval = get_obj_coefficients( cidx );
   for( std::size_t j = 0 ; j < cidx.size() ; ++j )
    nval[ j ] += oldval[ j ];

   CPXchgobj( env , lp , cidx.size() , cidx.data() , nval.data() );
   return;
   }

  if( memo_cast< const DQuadFunction * >( f ) ) {
   // quadratic objective function

   if( ( ! memo_cast< const C05FunctionModLinRngd * >( modl ) ) &&
       ( ! memo_cast< const C05FunctionModLinSbst * >( modl ) ) )
    throw( std::logic_error(
                "CPXMILPSolver: unknown type of C05FunctionModLinRngd" ) );

   std::vector< double > nval( modl->vars().size() );
   std::vector< int > cidx( modl->vars().size() );
   auto nvit = nval.begin();
   auto cidxit = cidx.begin();

   // we exploit the delta() vector of C05FunctionModLin, giving the difference
   // between the new and the old value of the linear coefficient, to update
   // the objective values without having to recompute them: since they are
   // (potentially) a sum of terms, recomputing them would require fetching
   // back all the terms, while the delta() can just be applied to the sum;
   // as in the linear case, every delta is applied in queue order
   for( Block::Index i = 0 ; i < modl->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( modl->vars()[ i ] );

    if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() ) {
     *(cidxit++) = vidx;
     *(nvit++) = w * modl->delta()[ i ];
     }
   }

   // a Variable that is not a column has no entry
   cidx.resize( std::distance( cidx.begin() , cidxit ) );
   nval.resize( cidx.size() );

   // the old coefficients, all read before any is written
   auto oldval = get_obj_coefficients( cidx );
   for( std::size_t j = 0 ; j < cidx.size() ; ++j )
    nval[ j ] += oldval[ j ];

   CPXchgobj( env , lp , cidx.size() , cidx.data() , nval.data() );
   return;
   }

  // This should never happen
  throw( std::invalid_argument(
             "CPXMILPSolver::objective_function_modification: "
             "unknown type of Objective Function" ) );
  }

 // C05FunctionMod- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto modl = memo_cast< const C05FunctionMod * >( mod ) ) {

  if( modl->type() == C05FunctionMod::NothingChanged ) {

   const auto shift = modl->shift();

   if( ( shift == FunctionMod::INFshift ) ||
       ( shift == - FunctionMod::INFshift ) ||
       ( std::isnan( shift ) ) )
    throw( std::logic_error(
               "CPXMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Objective Function" ) );

   constant_value += w * shift;
   return;
   }

  auto qf = memo_cast< const QuadFunction * >( f );
  auto dqf = memo_cast< const DQuadFunction * >( f );
  if( ( ! qf ) && ( ! dqf ) )
    throw( std::logic_error(
               "CPXMILPSolver::objective_function_modification: "
               "unexpected *C05FunctionMod* from Linear Objective" ) );

  // Select correct quadratic function
  auto fqf = ( qf ) ? qf : dqf;

  if( auto modlr = memo_cast< const DQuadFunctionModRngd * >( modl ) ) {
   // we exploit the delta() vector of DQuadFunctionModRngd, giving the
   // difference between the new and the old value of both linear and
   // quadratic coefficient, to update the objective values without having
   // to recompute them: since they are (potentially) a sum of terms,
   // recomputing them would require fetching back all the terms, while the
   // delta() can just be applied to the sum
   c_Vec_p_Var * vars = & modlr->vars();
   c_v_coeff_pair * delta_coeff = & modlr->delta();

   std::vector< double > nval( vars->size() );
   std::vector< int > cidx( vars->size() );
   auto nvit = nval.begin();
   auto cidxit = cidx.begin();
   auto dcoeffit = delta_coeff->begin();

   // every delta is applied in queue order, also that of a Variable that a
   // later Modification still in the queue has removed from the Function:
   // its removal takes away the coefficients it has then
   for( auto v : *vars ) {
    const auto & dc = *(dcoeffit++);
    if( int cidx = index_of_variable( memo_cast< ColVariable * >( v ) ) ;
        cidx < Inf< int >() ) {
     *(cidxit++) = cidx;
      
     // the delta of the linear coefficient, the old one being read later
     *(nvit++) = w * std::get< 0 >( dc );

     // Retrieve old quadratic coefficient
     double oldqval;
     CPXgetqpcoef( env , lp , cidx , cidx , &oldqval ); 

     // quadratic coefficients need be changed one at a time
     // NOTE: We need to check if the coefficient is close to machine 
     // precision, and if it is, set it to 0. This is because in quadratic 
     // functions, the sign of the coefficient is critical to determining 
     // convexity. If the sign is ambiguous due to its small value, we 
     // should assign it a value of 0.
     double eps = 1e-12;
     double newval = oldqval + 2 * w * std::get< 1 >( dc );
     if( std::abs( newval ) <= eps * std::max( std::abs( newval ) , 1.0 ) )
      CPXchgqpcoef( env , lp , cidx , cidx , 0 );
     else
      CPXchgqpcoef( env , lp , cidx , cidx , newval );
     }
    }

   auto nsz = std::distance( nval.begin() , nvit );
   cidx.resize( nsz );
   nval.resize( nsz );

   // the old linear coefficients, all read before any is written
   auto oldval = get_obj_coefficients( cidx );
   for( std::size_t j = 0 ; j < cidx.size() ; ++j )
    nval[ j ] += oldval[ j ];

   CPXchgobj( env , lp , nsz , cidx.data() , nval.data() );
   return;
   }
  else if( auto modls =
            memo_cast< const DQuadFunctionModSbst * >( modl ) ) {
   // we exploit the delta() vector of DQuadFunctionModSbst, giving the
   // difference between the new and the old value of both linear and
   // quadratic coefficient, to update the objective values without having
   // to recompute them: since they are (potentially) a sum of terms,
   // recomputing them would require fetching back all the terms, while the
   // delta() can just be applied to the sum
   c_Vec_p_Var * vars = & modls->vars();
   c_v_coeff_pair * delta_coeff = & modls->delta();

   std::vector< double > nval( vars->size() );
   std::vector< int > cidx( vars->size() );
   auto nvit = nval.begin();
   auto cidxit = cidx.begin();
   auto dcoeffit = delta_coeff->begin();

   // every delta is applied in queue order, also that of a Variable that a
   // later Modification still in the queue has removed from the Function:
   // its removal takes away the coefficients it has then
   for( auto v : *vars ) {
    const auto & dc = *(dcoeffit++);
    if( int cidx = index_of_variable( memo_cast< ColVariable * >( v ) ) ;
        cidx < Inf< int >() ) {
     *(cidxit++) = cidx;
      
     // the delta of the linear coefficient, the old one being read later
     *(nvit++) = w * std::get< 0 >( dc );

     // Retrieve old quadratic coefficient
     double oldqval;
     CPXgetqpcoef( env , lp , cidx , cidx , &oldqval ); 

     // quadratic coefficients need be changed one at a time
     // NOTE: We need to check if the coefficient is close to machine 
     // precision, and if it is, set it to 0. This is because in quadratic 
     // functions, the sign of the coefficient is critical to determining 
     // convexity. If the sign is ambiguous due to its small value, we 
     // should assign it a value of 0.
     double eps = 1e-12;
     double newval = oldqval + 2 * w * std::get< 1 >( dc );
     if( std::abs( newval ) <= eps * std::max( std::abs( newval ) , 1.0 ) )
      CPXchgqpcoef( env , lp , cidx , cidx , 0 );
     else
      CPXchgqpcoef( env , lp , cidx , cidx , newval );
     }
    }

   auto nsz = std::distance( nval.begin() , nvit );
   cidx.resize( nsz );
   nval.resize( nsz );

   // the old linear coefficients, all read before any is written
   auto oldval = get_obj_coefficients( cidx );
   for( std::size_t j = 0 ; j < cidx.size() ; ++j )
    nval[ j ] += oldval[ j ];

   CPXchgobj( env , lp , nsz , cidx.data() , nval.data() );
   return;
   }
  else if( auto modlq = memo_cast< const QuadFunctionModSbst * >( modl ) ) {
   // we exploit the delta() vector of QuadFunctionModSbst, giving the
   // difference between the new and the old value of both linear and
   // quadratic coefficient, to update the objective values without having
   // to recompute them: since they are (potentially) a sum of terms,
   // recomputing them would require fetching back all the terms, while the
   // delta() can just be applied to the sum.
   // NOTE: in the actual version of QuadFunction, we expect to recieve one 
   // coefficient at time for each Modification.
   Subset idxs = fqf->map_index( modlq->vars() , modlq->subset() );
   c_Vec_p_Var vars = modlq->vars();
   Coefficient delta_coeff = w * modlq->delta();

   if( idxs.size() != 2 )
    throw( std::logic_error(
               "CPXMILPSolver::objective_function_modification: "
               "expected single coefficient Modification in "
               "QuadFunctionModSbst" ) );

   int idx1 =
    index_of_variable( memo_cast< ColVariable * >( vars[ 0 ] ) );
   int idx2 =
    index_of_variable( memo_cast< ColVariable * >( vars[ 1 ] ) );

   // Retrieve old quadratic coefficient
   double oldqval;
   CPXgetqpcoef( env , lp , idx1 , idx2 , &oldqval );

   // Update quadratic coefficient
   // NOTE: We need to check if the coefficient is close to machine 
   // precision, and if it is, set it to 0. This is because in quadratic 
   // functions, the sign of the coefficient is critical to determining 
   // convexity. If the sign is ambiguous due to its small value, we 
   // should assign it a value of 0.
   double eps = 1e-12;
   double newval = oldqval + delta_coeff;
   if( std::abs( newval ) <= eps * std::max( std::abs( newval ) , 1.0 ) )
    CPXchgqpcoef( env , lp , idx1 , idx2 , 0 );
   else
    CPXchgqpcoef( env , lp , idx1 , idx2 , newval );
   
   return;
   }
  else
    throw( std::logic_error(
               "CPXMILPSolver: unknown type of *QuadFunctionMod*" ) );
 }

 // Fallback method - Update all costs
 // --------------------------------------------------------------------------
 // reload_objective( f );

 }  // end( CPXMILPSolver::objective_function_modification )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::set_linear_objective( const std::vector< double > & obj )
{
 if( obj.empty() )
  return;
 std::vector< int > idx( obj.size() );
 std::iota( idx.begin() , idx.end() , 0 );
 if( int status = CPXchgobj( env , lp , int( obj.size() ) , idx.data() ,
			     obj.data() ) )
  throw( std::runtime_error( "CPXMILPSolver::set_linear_objective: "
			     "CPXchgobj returned with status " +
			     std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::set_reserved_coefs( const std::vector< int > & rows ,
					const std::vector< int > & cols ,
					const std::vector< double > & vals )
{
 // a reserved row is a linear one of CPLEX [see cpx_linear_row()]
 std::vector< int > r( rows.size() );
 for( std::size_t k = 0 ; k < rows.size() ; ++k )
  r[ k ] = cpx_linear_row( rows[ k ] );
 if( int status = CPXchgcoeflist( env , lp , int( r.size() ) , r.data() ,
				  cols.data() , vals.data() ) )
  throw( std::runtime_error( "CPXMILPSolver::set_reserved_coefs: "
			     "CPXchgcoeflist returned with status " +
			     std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::set_reserved_rhs( const std::vector< int > & rows ,
				      const std::vector< double > & rhs )
{
 std::vector< int > r( rows.size() );
 std::vector< double > b( rows.size() );
 for( std::size_t k = 0 ; k < rows.size() ; ++k ) {
  r[ k ] = cpx_linear_row( rows[ k ] );
  b[ k ] = cpx_bound( rhs[ k ] );
  }
 if( int status = CPXchgrhs( env , lp , int( r.size() ) , r.data() ,
			     b.data() ) )
  throw( std::runtime_error( "CPXMILPSolver::set_reserved_rhs: "
			     "CPXchgrhs returned with status " +
			     std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::set_reserved_col_bounds( const std::vector< int > & cols ,
					     const std::vector< double > & lb ,
					     const std::vector< double > & ub )
{
 const auto n = cols.size();
 std::vector< int > ind( 2 * n );
 std::vector< char > lu( 2 * n );
 std::vector< double > bd( 2 * n );
 for( std::size_t k = 0 ; k < n ; ++k ) {
  ind[ 2 * k ] = ind[ 2 * k + 1 ] = cols[ k ];
  lu[ 2 * k ] = 'L';
  lu[ 2 * k + 1 ] = 'U';
  bd[ 2 * k ] = cpx_bound( lb[ k ] );
  bd[ 2 * k + 1 ] = cpx_bound( ub[ k ] );
  }
 if( int status = CPXchgbds( env , lp , int( ind.size() ) , ind.data() ,
			     lu.data() , bd.data() ) )
  throw( std::runtime_error( "CPXMILPSolver::set_reserved_col_bounds: "
			     "CPXchgbds returned with status " +
			     std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::set_quadratic_objective( const std::vector< int > & cols ,
                                    const std::vector< double > & vals )
{
 // CPLEX has a factor 1/2 in front of the quadratic part, and changes it
 // only in a quadratic problem: a linear one that gets a quadratic term is
 // loaded again; so is one whose quadratic part is not separable, where the
 // diagonal coefficient that CPXchgqpcoef() leaves is not the one it is
 // given
 const int type = CPXgetprobtype( env , lp );
 if( ( type != CPXPROB_QP ) && ( type != CPXPROB_MIQP ) ) {
  if( std::any_of( vals.begin() , vals.end() ,
                   []( double v ) { return( v != 0 ); } ) )
   f_reset = true;
  return;
  }
 if( CPXgetnumqpnz( env , lp ) > CPXgetnumquad( env , lp ) ) {
  f_reset = true;
  return;
  }
 for( std::size_t i = 0 ; i < cols.size() ; ++i )
  if( int status = CPXchgqpcoef( env , lp , cols[ i ] , cols[ i ] ,
                                 2 * vals[ i ] ) )
   throw( std::runtime_error( "CPXMILPSolver::set_quadratic_objective: "
                              "CPXchgqpcoef returned with status " +
                              std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::set_matrix_coefficients(
		       const std::vector< const FRowConstraint * > & rows ,
		       const std::vector< int > & cols ,
		       const std::vector< double > & vals )
{
 std::vector< int > r , c;
 std::vector< double > v;
 for( std::size_t i = 0 ; i < rows.size() ; ++i ) {
  const auto row = cpx_index_of_linear_constraint( rows[ i ] );
  if( row == Inf< int >() )  // the Constraint is not (yet?) there
   continue;
  r.push_back( row );
  c.push_back( cols[ i ] );
  v.push_back( vals[ i ] );
  }
 if( r.empty() )
  return;
 if( int status = CPXchgcoeflist( env , lp , int( r.size() ) , r.data() ,
				  c.data() , v.data() ) )
  throw( std::runtime_error( "CPXMILPSolver::set_matrix_coefficients: "
			     "CPXchgcoeflist returned with status " +
			     std::to_string( status ) ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::constraint_function_modification( const FunctionMod *mod )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::constraint_function_modification( mod );

 auto lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )
  return;

 auto row = cpx_index_of_linear_constraint( con );
 if( row == Inf< int >() )  // the constraint is not (yet?) there
  return;

 auto modl = memo_cast< const C05FunctionModLin * >( mod );
 if( ! modl )
  throw( std::logic_error(
             "CPXMILPSolver::constraint_function_modification: "
             "unexpected *C05FunctionModLin* from FRowConstraint" ) );

 Subset idxs;
 if( auto modlr = memo_cast< const C05FunctionModLinRngd * >( modl ) )
  idxs = lf->map_index( modl->vars() , modlr->range() );
 else
  if( auto modls = memo_cast< const C05FunctionModLinSbst * >( modl ) )
   idxs = lf->map_index( modl->vars() , modls->subset() );
  else
   throw( std::logic_error(
              "CPXMILPSolver::constraint_function_modification: "
              "unknown type of C05FunctionModLinRngd" ) );

 std::vector< double > nval( idxs.size() );
 std::vector< int > cidx( idxs.size() );
 auto nvit = nval.begin();
 auto idxit = idxs.begin();
 auto cidxit = cidx.begin();
 auto & cp = lf->get_v_var();

 for( auto v :  modl->vars() )
  if( auto idx = *(idxit++) ; idx < Inf< Index >() ) {
   *(nvit++) = cp[ idx ].second * constraints_weight( cp[ idx ].first , con );
   *(cidxit++) =
    index_of_variable( static_cast< const ColVariable * >( v ) );
   }

 auto nsz = std::distance( nval.begin() , nvit );
 cidx.resize( nsz );
 nval.resize( nsz );

 std::vector< int > rows( nsz , row );
 CPXchgcoeflist( env , lp , nsz , rows.data() , cidx.data() , nval.data() );

 // Fallback method - Reload all coefficients
 // --------------------------------------------------------------------------
 // reload_constraint( lf );

 }  // end( CPXMILPSolver::constraint_function_modification )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::objective_fvars_modification( const FunctionModVars *mod )
{
 // this is called in response to Variable being added to / removed from the
 // Objective; however, note that all Variable are supposed to exist at the
 // time this is called, so index_of_variable() is always correct

 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::objective_fvars_modification( mod );

 auto nv = mod->vars().size();
 if( ! nv )
  return;

 // check the modification type
 if( ( ! memo_cast< const LinearFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const DQuadFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const QuadFunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "CPXMILPSolver: this type of FunctionModVars is not handled"
				) );
 std::vector< int > indices;
 indices.reserve( nv );
 std::vector< double > values;
 values.reserve( nv );

 auto f = mod->function();
 const double w = objective_weight( f );
 auto nav = f->get_num_active_var();

 // while changing the coefficients, we have to be careful about the fact
 // that Modification are managed asynchronously with the model changes
 // although the added/removed Variable do exist in the internal data
 // structure of [ CPX ]MILPSolver since the Modification are managed
 // strictly in arrival order, they may no longer exist in the model;
 // more to the point, they may no longer be active in the LinearFunction

 if( memo_cast< const LinearFunction * >( f ) ) {
  // Linear objective function modification

  // Additions carry their initial coefficients; removals may carry the
  // negatives of their old coefficients. Both are increments to the total
  // objective coefficient, including contributions from other Functions.
  const Function::Vec_FunctionValue * delta = nullptr;
  if( mod->added() ) {
   auto modl = memo_cast< const LinearFunctionModVarsAddd * >( mod );
   if( ! modl )
    throw( std::invalid_argument(
               "CPXMILPSolver: unexpected linear objective addition" ) );
   delta = & modl->coeff();
   }
  else if( auto modr =
            memo_cast< const C05FunctionModVarsRngd * >( mod ) ) {
   if( modr->has_linear_delta() )
    delta = & modr->linear_delta();
   }
  else if( auto mods =
            memo_cast< const C05FunctionModVarsSbst * >( mod ) ) {
   if( mods->has_linear_delta() )
    delta = & mods->linear_delta();
   }

  // Numerical cleanup for cancellation after a removal. This is a relative
  // tolerance with an absolute floor, not a test of Function membership;
  // genuine contributions below this threshold are also rounded to zero.

  // Do not inspect current Function membership: additions and removals
  // must be applied in their queued order, even after later model changes.
  // Without a delta (a removal with no coefficient information) the whole
  // objective coefficient is zeroed.
  for( Block::Index i = 0 ; i < nv ; ++i ) {
   auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );

   if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
    indices.push_back( idx );
    values.push_back( delta ? w * ( *delta )[ i ] : 0.0 );
    }
   }

  if( delta && ( ! indices.empty() ) ) {
   // the old coefficients, all read before any is written
   auto oldval = get_obj_coefficients( indices );
   for( std::size_t j = 0 ; j < indices.size() ; ++j ) {
    const double change = values[ j ];
    double newval = oldval[ j ] + change;

    if( ! mod->added() ) {
     const double scale = std::max( { 1.0 , std::abs( oldval[ j ] ) ,
                                           std::abs( change ) } );
     if( std::isfinite( newval ) &&
         ( std::abs( newval ) <= obj_removal_tol * scale ) )
      newval = 0.0;
     }

    values[ j ] = newval;
    }
   }

  if( ! indices.empty() )
   CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );
  return;
 }

 if( auto qf = memo_cast< const QuadFunction * >( f ) ) {
  // Quadratic objective function modification
  
  // Firstly check if we are simply removing variables
  // the non-diagonal terms of the removed Variable have already been taken
  // away by the QuadFunctionModSbst issued before this one
  if( ! mod->added() ) {
   remove_from_objective( mod );
   return;
   }

  auto modq =
   memo_cast< const SMSpp_di_unipi_it::QuadFunctionModVarsAddd * >( mod );
  if( ! modq )
    // This should never happen
    throw( std::invalid_argument(
               "CPXMILPSolver: unexpected type of Objective Function "
               "Modification" ) );

  // we exploit the od_terms() vector of QuadFunctionModVarsAddd, giving the
  // sum between the new and the old value of the quadratic coefficient, to
  // update the objective values without having to recompute them: since
  // they are (potentially) a sum of terms, recomputing them would require
  // fetching back all the terms, while the coeff() can just be applied to
  // the sum.
  
  for( auto t : modq->od_terms() ) {
    int loc_idx1 = std::get<0>( t );
    int loc_idx2 = std::get<1>( t );

    auto var1 = qf->get_active_var( loc_idx1 );
    auto var2 = qf->get_active_var( loc_idx2 );

    int glob_idx1 =
     index_of_variable( memo_cast< ColVariable * >( var1 ) );
    int glob_idx2 =
     index_of_variable( memo_cast< ColVariable * >( var2 ) );

    // Retrieve old quadratic coefficient
    double oldqval;
    CPXgetqpcoef( env , lp , glob_idx1 , glob_idx2 , &oldqval ); 

    // quadratic coefficients need be changed one at a time
    CPXchgqpcoef( env , lp , glob_idx1 , glob_idx2 ,
                  oldqval + ( w * std::get< 2 >( t ) ) );
  }
  // Here we don't need any return, as we know that any QuadFunction
  // derives from a DQuadFunction
 }

 if( auto dqf = memo_cast< const DQuadFunction * >( f ) ) {
  // Separable quadratic objective function modification

  // Firstly check if we are simply removing variables
  if( ! mod->added() ) {
   remove_from_objective( mod );
   return;
   }

  auto modq =
   memo_cast< const SMSpp_di_unipi_it::DQuadFunctionModVarsAddd * >( mod );
  if( ! modq )
    // This should never happen
    throw( std::invalid_argument(
               "CPXMILPSolver: unexpected type of Objective Function "
               "Modification" ) );

  // we exploit the coeff() vector of DQuadFunctionModVarsAddd, giving the sum
  // between the new and the old value of both the linear and quadratic
  // coefficient, to update the objective values without having to recompute 
  // them: since they are (potentially) a sum of terms, recomputing them 
  // would require fetching back all the terms, while the coeff()
  // can just be applied to the sum
  
  for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
    auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );

    if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
      // a Variable that is not (any longer) in the Function changes nothing,
      // and the two vectors stay of the same length
      if( auto cidx = dqf->is_active( var ) ; cidx < nav ) {
        double oldqval;
        CPXgetqpcoef( env , lp , idx , idx , &oldqval );

        // the delta of the linear coefficient, the old one being read later
        indices.push_back( idx );
        values.push_back( w * modq->coeff()[ i ].first );
        CPXchgqpcoef( env , lp , idx , idx ,
                      oldqval + w * 2 * modq->coeff()[ i ].second );
      }
    }
  }

  // the old linear coefficients, all read before any is written
  auto oldval = get_obj_coefficients( indices );
  for( std::size_t j = 0 ; j < indices.size() ; ++j )
   values[ j ] += oldval[ j ];

  CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );
  return;
 }

 // This should never happen
 throw( std::invalid_argument(
            "CPXMILPSolver::objective_fvars_modification: "
            "unknown type of Objective Function Modification" ) );

 }  // end( CPXMILPSolver::objective_fvars_modification )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::remove_from_objective( const FunctionModVars * mod )
{
 // the coefficients that the other Objective give the Variable stay: those
 // of the Function of mod are taken away [see removal_deltas()], or, when
 // mod does not carry them, the coefficients are set to those of the
 // objective as it is [see objective_coefficients()]
 std::vector< int > indices;
 std::vector< std::array< double , 2 > > d;
 std::vector< const ColVariable * > vars;
 for( Block::Index i = 0 ; i < mod->vars().size() ; ++i ) {
  auto var = static_cast< const ColVariable * >( mod->vars()[ i ] );
  if( auto idx = index_of_variable( var ) ; idx < Inf< int >() ) {
   indices.push_back( idx );
   d.push_back( removal_deltas( mod , i ) );
   vars.push_back( var );
   }
  }
 if( indices.empty() )
  return;

 // the old linear coefficients, all read before any is written
 auto values = get_obj_coefficients( indices );
 for( std::size_t j = 0 ; j < indices.size() ; ++j ) {
  if( std::isnan( d[ j ][ 0 ] ) || std::isnan( d[ j ][ 1 ] ) ) {
   const auto c = objective_coefficients( * vars[ j ] );
   values[ j ] = c[ 0 ];
   CPXchgqpcoef( env , lp , indices[ j ] , indices[ j ] , 2 * c[ 1 ] );
   continue;
   }
  values[ j ] += d[ j ][ 0 ];
  if( d[ j ][ 1 ] != 0 ) {
   double oldq;
   CPXgetqpcoef( env , lp , indices[ j ] , indices[ j ] , & oldq );
   CPXchgqpcoef( env , lp , indices[ j ] , indices[ j ] ,
		 oldq + 2 * d[ j ][ 1 ] );
   }
  }
 CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::constraint_fvars_modification(
						const FunctionModVars * mod )
{
 // this is called in response to Variable being added to / removed from the
 // Constraint; however, note that all Variable are supposed to exist at the
 // time this is called, so index_of_variable() is always correct

 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::constraint_fvars_modification( mod );

 auto lf = memo_cast< const LinearFunction * >( mod->function() );
 if( ! lf )
  return;

 auto nv = mod->vars().size();
 if( ! nv )
  return;

 // check the modification type
 if( ( ! memo_cast< const C05FunctionModVarsAddd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsRngd * >( mod ) ) &&
     ( ! memo_cast< const C05FunctionModVarsSbst * >( mod ) ) )
  throw( std::invalid_argument(
             "CPXMILPSolver: this type of FunctionModVars is not handled"
				) );

 auto con = memo_cast< const FRowConstraint * >( lf->get_Observer() );
 if( ! con )  // non-FRowConstraint Mods are silently ignored
  return;

 auto cidx = cpx_index_of_linear_constraint( con );
 if( cidx == Inf< int >() )
  return;

 std::vector< int > indices;
 indices.reserve( nv );
 std::vector< double > values;
 values.reserve( mod->vars().size() );
 std::vector< int > rows( nv , cidx );

 auto nav = lf->get_num_active_var();

 // while changing the coefficients, we have to be careful about the fact
 // that Modification are managed asynchronously with the model changes
 // although the added/removed Variable do exist in the internal data
 // structure of [ CPX ]MILPSolver since the Modification are managed
 // strictly in arrival order, they may no longer exist in the model;
 // more to the point, they may no longer be active in the LinearFunction

 // get indices and coefficients
 for( auto v : mod->vars() ) {
  auto var = static_cast< const ColVariable * >( v );
  if( auto vidx = index_of_variable( var ) ; vidx < Inf< int >() ) {
   indices.push_back( vidx );
   if( mod->added() ) {
    auto idx = lf->is_active( var );
    values.push_back( idx < nav ? lf->get_coefficient( idx ) *
                      constraints_weight( var , con ) : 0 );
    }
   else
    values.push_back( 0 );
   }
  }

 // update the coefficients
 CPXchgcoeflist( env , lp , indices.size() , rows.data() ,
		 indices.data() , values.data() );

 }  // end( CPXMILPSolver::constraint_fvars_modification )

/*----------------------------------------------------------------------------

void CPXMILPSolver::dynamic_modification( const BlockModAD * mod )
{
 MILPSolver::dynamic_modification( mod );
 }

----------------------------------------------------------------------------*/

void CPXMILPSolver::add_dynamic_constraint( const FRowConstraint * con )
{
 add_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::add_dynamic_constraints(
          const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // the linear rows in CSR form, with the sense and the rhs of each, the
 // positions and the ranges of the ranged ones; a quadratic row with a
 // linear part is q x + v here, one with none has no linear row
 std::vector< const FRowConstraint * > batch;
 batch.reserve( cons.size() );
 std::vector< int > rmatbeg;
 rmatbeg.reserve( cons.size() );
 std::vector< int > rmatind;
 std::vector< double > rmatval;
 std::vector< char > sense;
 sense.reserve( cons.size() );
 std::vector< double > rhs;
 rhs.reserve( cons.size() );
 std::vector< int > rngidx;
 std::vector< double > rngval;

 // the quadratic rows: position in batch, v (-1 if no linear part), sense
 // and rhs, and Q in the triplets of CPXaddqconstr()
 struct QRow {
  int pos;
  int aux;
  char sense;
  double rhs;
  std::vector< int > qidx1 , qidx2;
  std::vector< double > qcoeff;
  };
 std::vector< QRow > qrows;

 const auto idx_of = [ this ]( const ColVariable * v ) {
                      return( index_of_variable( v ) );
                      };

 std::vector< int > lind;
 std::vector< double > lval;
 std::map< mat_indices , double > qmat;

 for( auto * c : cons ) {
  if( ! c )
   continue;

  // the (lhs, rhs) pair in the sense-and-rhs format of CPLEX; a row with
  // lhs > rhs is a feasible equality at rhs, and compute() answers
  // kInfeasible while it stays so [see MILPSolver::track_inverted_row()]
  auto con_lhs = c->get_lhs();
  auto con_rhs = c->get_rhs();
  char sns;
  double r , rng = 0;
  if( con_lhs >= con_rhs ) {
   sns = 'E';
   r = con_rhs;
   }
  else
   if( con_lhs == -Inf< double >() ) {
    sns = 'L';
    r = con_rhs;
    }
   else
    if( con_rhs == Inf< double >() ) {
     sns = 'G';
     r = con_lhs;
     }
    else {
     sns = 'R';
     r = con_lhs;
     rng = con_rhs - con_lhs;
     }
  r = cpx_bound( r );

  // a row with no Function is an empty one; a quadratic one with no
  // quadratic part is a linear one
  bool linear = true;
  const int beg = int( rmatind.size() );
  if( auto f = c->get_function() ) {
   if( auto lf = memo_cast< const LinearFunction * >( f ) )
    scatter_lf_to_csr( lf , idx_of , rmatind , rmatval );
   else {
    if( ! is_quad_function( f ) )
     throw( std::invalid_argument(
               "CPXMILPSolver::add_dynamic_constraints: the FRowConstraint "
               "is neither linear nor quadratic" ) );
    read_quad_row( *c , lind , lval , qmat );
    rmatind.insert( rmatind.end() , lind.begin() , lind.end() );
    rmatval.insert( rmatval.end() , lval.begin() , lval.end() );
    if( ! qmat.empty() ) {
     linear = false;
     QRow qr{ int( batch.size() ) , -1 , sns , r , {} , {} , {} };
     if( lind.empty() )  // x^T Q x <= q_0 alone
      qcon_triplets( qmat , qr.qidx1 , qr.qidx2 , qr.qcoeff , true );
     else {
      // q x + v <= q_0 and v >= x^T Q x, i.e., v - x^T Q x >= 0
      qr.aux = cpx_take_aux();
      rmatind.push_back( qr.aux );
      rmatval.push_back( 1 );
      qcon_triplets( qmat , qr.qidx1 , qr.qidx2 , qr.qcoeff , false );
      qr.sense = ( sns == 'L' ) ? 'G' : ( sns == 'G' ) ? 'L' : 'E';
      qr.rhs = 0;
      }
     qrows.push_back( std::move( qr ) );
     }
    }
   }

  batch.push_back( c );
  if( ( ! linear ) && ( qrows.back().aux == -1 ) )
   continue;  // no linear row in CPLEX

  if( sns == 'R' ) {
   rngidx.push_back( int( rmatbeg.size() ) );
   rngval.push_back( rng );
   }
  rmatbeg.push_back( beg );
  sense.push_back( sns );
  rhs.push_back( r );
  }

 if( batch.empty() )
  return;

 const int n = int( rmatbeg.size() );
 const int first = CPXgetnumrows( env , lp );
 const int base = numrows;

 // the dictionaries of all the rows at once, in the order of the batch
 // [see MILPSolver::register_dynamic_constraints()]
 register_dynamic_constraints( batch );

 if( n ) {
  const int rc = CPXaddrows( env , lp , 0 , n , int( rmatind.size() ) ,
                             rhs.data() , sense.data() , rmatbeg.data() ,
                             rmatind.data() , rmatval.data() ,
                             nullptr , nullptr );
  if( rc )
   throw( std::runtime_error(
               std::string( "CPXMILPSolver::add_dynamic_constraints: "
                            "CPXaddrows returned status " ) +
               std::to_string( rc ) ) );

  // the ranges, the new rows being at the end
  if( ! rngidx.empty() ) {
   for( auto & i : rngidx )
    i += first;
   CPXchgrngval( env , lp , int( rngidx.size() ) , rngidx.data() ,
                 rngval.data() );
   }

  basis_add( n );
  }

 // the quadratic constraints, appended to those of CPLEX, and the maps of
 // all the rows, -1 for the linear ones
 if( qrows.empty() && cpx_quad_con_aux.empty() )
  return;
 cpx_quad_var_aux.resize( numrows , -1 );
 cpx_quad_con_aux.resize( numrows , -1 );
 for( auto & qr : qrows ) {
  const int row = base + qr.pos;
  cpx_quad_con_aux[ row ] = CPXgetnumqconstrs( env , lp );
  cpx_add_qconstr( row , qr.aux , qr.sense , qr.rhs , qr.qidx1 , qr.qidx2 ,
                   qr.qcoeff , nullptr );
  cpx_quad_var_aux[ row ] = qr.aux;
  if( qr.aux == -1 )
   cpx_qrows_nolin.push_back( row );  // the rows come in order
  }

 // the first quadratic constraint makes the problem a QCP
 if( ! qrows.empty() )
  cpx_retype();

 }  // end( CPXMILPSolver::add_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::cpx_add_qconstr( int row , int aux , char sense ,
                                     double rhs ,
                                     const std::vector< int > & qidx1 ,
                                     const std::vector< int > & qidx2 ,
                                     const std::vector< double > & qcoeff ,
                                     const char * name )
{
 // CPLEX has no ranged quadratic constraint, and takes the sense 'R' of
 // one with no linear part as 'L', losing its left-hand side
 if( sense == 'R' )
  refuse( "CPXMILPSolver::cpx_add_qconstr: row " + std::to_string( row ) +
          " is a ranged quadratic row with no linear part, which CPLEX "
          "does not take" );

 const int lnz = ( aux == -1 ) ? 0 : 1;
 const double one = 1;
 const int rc = CPXaddqconstr( env , lp , lnz , int( qidx1.size() ) , rhs ,
                               sense , lnz ? & aux : nullptr ,
                               lnz ? & one : nullptr , qidx1.data() ,
                               qidx2.data() , qcoeff.data() , name );
 if( rc )
  refuse( "CPXMILPSolver::cpx_add_qconstr: CPXaddqconstr returned status " +
          std::to_string( rc ) + " on row " + std::to_string( row ) +
          " of sense " + std::string( 1 , sense ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::cpx_retype( void )
{
 const bool mip = int_vars > 0;
 const bool qcon = CPXgetnumqconstrs( env , lp ) > 0;
 const bool qobj = CPXgetnumquad( env , lp ) > 0;
 const int type = qcon ? ( mip ? CPXPROB_MIQCP : CPXPROB_QCP ) :
                  qobj ? ( mip ? CPXPROB_MIQP : CPXPROB_QP ) :
                         ( mip ? CPXPROB_MILP : CPXPROB_LP );
 const int now = CPXgetprobtype( env , lp );
 if( ( now == type ) ||
     ( now == CPXPROB_FIXEDMILP && type == CPXPROB_MILP ) ||
     ( now == CPXPROB_FIXEDMIQP && type == CPXPROB_MIQP ) )
  return;
 if( const int rc = CPXchgprobtype( env , lp , type ) )
  throw( std::runtime_error( "CPXMILPSolver::cpx_retype: CPXchgprobtype "
                             "returned status " + std::to_string( rc ) ) );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::cpx_take_aux( void )
{
 static const char lu[] = { 'L' , 'U' };
 const double bd[] = { -CPX_INFBOUND , CPX_INFBOUND };

 if( ! cpx_free_aux.empty() ) {
  const int aux = cpx_free_aux.back();
  cpx_free_aux.pop_back();
  const int ix[] = { aux , aux };
  CPXchgbds( env , lp , 2 , ix , lu , bd );
  return( aux );
  }

 // a new continuous free column, born empty and with no cost
 const int aux = add_fake_cols( 1 );
 const char ctype = 'C';
 const int rc = CPXnewcols( env , lp , 1 , nullptr , & bd[ 0 ] , & bd[ 1 ] ,
                            int_vars > 0 ? & ctype : nullptr , nullptr );
 if( rc )
  throw( std::runtime_error( "CPXMILPSolver::cpx_take_aux: CPXnewcols "
                             "returned status " + std::to_string( rc ) ) );
 basis_add( 0 , { bd[ 0 ] } , { bd[ 1 ] } );
 return( aux );

 }  // end( CPXMILPSolver::cpx_take_aux )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::add_dynamic_variable( const ColVariable * var )
{
 add_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::add_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 add_dynamic_variables( vars , std::vector< double >() );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::add_dynamic_variables(
                            const std::vector< const ColVariable * > & vars ,
                            const std::vector< double > & obj )
{
 if( vars.empty() )
  return;

 const bool was_mip = int_vars > 0;  // was a MIP before the change

 // the dictionaries, the counters and the bounds of all the columns at once
 register_dynamic_variables( vars );

 const bool is_mip = int_vars > 0;  // is a MIP after the change

 // the columns, each born empty with its bounds and its type
 const int k = int( vars.size() );
 const int first = CPXgetnumcols( env , lp );
 std::vector< double > lbs( k ) , ubs( k );
 std::vector< char > types( k );
 for( int i = 0 ; i < k ; ++i ) {
  auto var = vars[ i ];
  auto bd = CPXMILPSolver::get_problem_bounds( *var );
  fix_bounds( *var , bd );  // a Variable may come already fixed
  lbs[ i ] = bd[ 0 ];
  ubs[ i ] = bd[ 1 ];
  if( var->is_integer() && ( ! relax_int_vars ) )
   types[ i ] = ( var->is_unitary() && var->is_positive() ) ? 'B' : 'I';
  else
   types[ i ] = 'C';
  }

 // all in one call; the types go with them only if the problem is a MIP
 // already, as they would make it one
 const int rc = CPXnewcols( env , lp , k , obj.empty() ? nullptr : obj.data() ,
                            lbs.data() , ubs.data() ,
                            was_mip ? types.data() : nullptr , nullptr );
 if( rc )
  throw( std::runtime_error(
              std::string( "CPXMILPSolver::add_dynamic_variables: "
                           "CPXnewcols returned status " ) +
              std::to_string( rc ) ) );

 basis_add( 0 , lbs , ubs );

 // adding columns does not make a MIP continuous, so the type of the
 // problem changes only if the first integer columns come
 if( was_mip || ( ! is_mip ) )
  return;

 switch( CPXgetprobtype( env, lp ) ) {
  case( CPXPROB_LP ): CPXchgprobtype( env , lp , CPXPROB_MILP ); break;
  case( CPXPROB_QP ): CPXchgprobtype( env , lp , CPXPROB_MIQP ); break;
  case( CPXPROB_QCP ): CPXchgprobtype( env , lp , CPXPROB_MIQCP ); break;
  default:
   throw( std::runtime_error(
              "CPXMILPSolver::add_dynamic_variables: "
              "wrong CPLEX problem type" ) );
  }

 // all the ctype values are given, the old columns being continuous
 std::vector< char > ctype( first , 'C' );
 ctype.insert( ctype.end() , types.begin() , types.end() );
 CPXcopyctype( env , lp , ctype.data() );

 }  // end( CPXMILPSolver::add_dynamic_variables )

/*--------------------------------------------------------------------------*/
void CPXMILPSolver::add_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::add_dynamic_bound( con );

 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )
  throw( std::logic_error(
             "CPXMILPSolver::add_dynamic_bound: "
             "added a bound on no Variable" ) );

 auto idx = index_of_variable( var );
 if( idx == Inf< int >() )
  throw( std::logic_error(
             "CPXMILPSolver::add_dynamic_bound: "
             "added a bound on unknown Variable"
			   ) );

 std::array< int , 2 > indices = { idx , idx };
 static std::array< char , 2 > lu = { 'L' , 'U' };
 auto bd = CPXMILPSolver::get_problem_bounds( *var );

 CPXchgbds( env , lp , 2 , indices.data() , lu.data() , bd.data() );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::remove_dynamic_constraint( const FRowConstraint * con )
{
 remove_dynamic_constraints( { con } );
 }

/*--------------------------------------------------------------------------*/

namespace {

/// deletes the sorted and distinct rows or columns del with one call
/** One CPXdel[ rows | cols ]() if they are contiguous, else one
 * CPXdelset[ rows | cols ]() with the mask of the n there are. */

void cpx_del( CPXCENVptr env , CPXLPptr lp , const std::vector< int > & del ,
              int n , bool rows )
{
 if( del.back() - del.front() + 1 == int( del.size() ) ) {
  if( rows )
   CPXdelrows( env , lp , del.front() , del.back() );
  else
   CPXdelcols( env , lp , del.front() , del.back() );
  return;
  }

 std::vector< int > mask( n , 0 );
 for( auto i : del )
  mask[ i ] = 1;
 if( rows )
  CPXdelsetrows( env , lp , mask.data() );
 else
  CPXdelsetcols( env , lp , mask.data() );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::remove_dynamic_constraints(
                         const std::vector< const FRowConstraint * > & cons )
{
 if( cons.empty() )
  return;

 // the rows to delete, with the indices of the model as it is now
 std::vector< int > rows;
 rows.reserve( cons.size() );
 for( auto * con : cons ) {
  int index = index_of_dynamic_constraint( con );
  if( index == Inf< int >() )
   throw( std::runtime_error(
              "CPXMILPSolver::remove_dynamic_constraints: "
              "dynamic constraint not found" ) );
  rows.push_back( index );
  }
 std::sort( rows.begin() , rows.end() );
 rows.erase( std::unique( rows.begin() , rows.end() ) , rows.end() );

 // what CPLEX has of them: the linear rows, the quadratic constraints and
 // the columns v, of which the fake ones go and the reserved ones become
 // inert and free [see cpx_free_aux]
 std::vector< int > lin , qcon , aux;
 lin.reserve( rows.size() );
 for( auto i : rows ) {
  if( ! is_quad_row( i ) ) {
   lin.push_back( cpx_linear_row( i ) );
   continue;
   }
  qcon.push_back( cpx_quad_con_aux[ i ] );
  const int v = cpx_quad_var_aux[ i ];
  if( v == -1 )
   continue;
  lin.push_back( cpx_linear_row( i ) );
  if( is_reserved_col( v , cpx_aux_col0 , cpx_aux_cols ) ) {
   static const char lu[] = { 'L' , 'U' };
   static const double zero[] = { 0 , 0 };
   const int ix[] = { v , v };
   CPXchgbds( env , lp , 2 , ix , lu , zero );
   cpx_free_aux.push_back( v );
   }
  else
   aux.push_back( v );
  }

 if( ! lin.empty() ) {
  cpx_del( env , lp , lin , CPXgetnumrows( env , lp ) , true );
  basis_del( lin , true );
  }

 // the quadratic constraints, from the last, each one moving those after
 std::sort( qcon.begin() , qcon.end() );
 for( auto k = qcon.rbegin() ; k != qcon.rend() ; ++k )
  CPXdelqconstrs( env , lp , *k , *k );

 // with no quadratic constraint left, the problem is what a load makes of
 // it, an LP among them, with the simplex, its basis and its duals
 if( ! qcon.empty() )
  cpx_retype();

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_constraints( cons );

 // the maps of the rows that are left, renumbered
 if( ! cpx_quad_con_aux.empty() ) {
  std::size_t w = 0;
  for( std::size_t i = 0 , d = 0 ; i < cpx_quad_con_aux.size() ; ++i ) {
   if( ( d < rows.size() ) && ( int( i ) == rows[ d ] ) ) {
    ++d;
    continue;
    }
   int q = cpx_quad_con_aux[ i ];
   if( q != -1 )
    q -= int( std::lower_bound( qcon.begin() , qcon.end() , q ) -
              qcon.begin() );
   cpx_quad_con_aux[ w ] = q;
   cpx_quad_var_aux[ w++ ] = cpx_quad_var_aux[ i ];
   }
  cpx_quad_con_aux.resize( w );
  cpx_quad_var_aux.resize( w );
  }

 std::size_t w = 0;
 for( auto i : cpx_qrows_nolin )
  if( const int j = shifted_index( i , rows ) ; j >= 0 )
   cpx_qrows_nolin[ w++ ] = j;
 cpx_qrows_nolin.resize( w );

 // the fake columns v, those after them moving down
 if( ! aux.empty() ) {
  std::sort( aux.begin() , aux.end() );
  cpx_del( env , lp , aux , CPXgetnumcols( env , lp ) , false );
  basis_del( aux , false );
  remove_fake_cols( aux );
  cpx_shift_aux( aux );
  }

 }  // end( CPXMILPSolver::remove_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::remove_dynamic_variable( const ColVariable * var )
{
 remove_dynamic_variables( { var } );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::remove_dynamic_variables(
                            const std::vector< const ColVariable * > & vars )
{
 if( vars.empty() )
  return;

 // the CPLEX columns of the variables, which are those of the base, all
 // with the indices of the model as it is now
 std::vector< int > cols;
 cols.reserve( vars.size() );
 for( auto * var : vars ) {
  int index = index_of_dynamic_variable( var );
  if( index == Inf< int >() )
   throw( std::runtime_error(
              "CPXMILPSolver::remove_dynamic_variables: "
              "dynamic variable not found" ) );
  cols.push_back( index );
  }
 std::sort( cols.begin() , cols.end() );
 cols.erase( std::unique( cols.begin() , cols.end() ) , cols.end() );

 cpx_del( env , lp , cols , CPXgetnumcols( env , lp ) , false );

 basis_del( cols , false );

 // call the method of MILPSolver to update the dictionaries (only)
 forget_dynamic_variables( vars );

 // the fake columns v among the dynamic ones move down with them
 cpx_shift_aux( cols );

 }  // end( CPXMILPSolver::remove_dynamic_variables )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::cpx_shift_aux( const std::vector< int > & del )
{
 for( auto & v : cpx_quad_var_aux )
  if( v != -1 ) {
   v = shifted_index( v , del );
   if( v < 0 )
    throw( std::logic_error( "CPXMILPSolver::cpx_shift_aux: the column v "
                             "of a quadratic row is deleted" ) );
   }
 }

/*--------------------------------------------------------------------------*/
void CPXMILPSolver::remove_dynamic_bound( const OneVarConstraint * con )
{
 // no point in calling the method of MILPSolver, as it does nothing
 // MILPSolver::remove_dynamic_bound( con );

 // note: this only works because remove_dynamic_constraint[ s ]() do *not*
 //       clear the removed OneVarConstraint, and therefore we can easily
 //       reconstruct which ColVariable it was about
 auto var = static_cast< const ColVariable * >( con->get_active_var( 0 ) );
 if( ! var )  // this should never happen
  return;     // but in case, there is nothing to do

 int idx = index_of_variable( var );
 if( idx == Inf< int >() )  // the ColVariable has been removed
  return;                   // is strange, but there is nothing to do

 std::array< int , 2 > indices = { idx , idx };
 static std::array< char , 2 > lu = { 'L' , 'U' };
 auto bd = CPXMILPSolver::get_problem_bounds( *var );

 CPXchgbds( env , lp , 2 , indices.data() , lu.data() , bd.data() );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::callback( CPXCALLBACKCONTEXTptr context ,
			     CPXLONG contextid ) noexcept
{
 // the context of this call is the one of this thread, until the call
 // ends, also by an exception, when that of an enclosing call is back
 struct Frame {
  CallbackFrame old;
  explicit Frame( const CallbackFrame & now ) : old( f_cb_frame ) {
   f_cb_frame = now;
   }
  ~Frame() { f_cb_frame = old; }
  } frame( CallbackFrame{ this , context , contextid } );

 // an exception must not cross CPLEX: the first one is kept, and CPLEX is
 // told to stop by the nonzero return value
 try {
  return( guts_of_callback( context , contextid ) );
  }
 catch( ... ) {
  if( ! f_cb_failed.exchange( true ) )
   f_cb_exception = std::current_exception();
  return( 1 );
  }
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::guts_of_callback( CPXCALLBACKCONTEXTptr context ,
				     CPXLONG contextid )
{
 // main switch: depending on contextid - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 switch( contextid ) {
  case( CPX_CALLBACKCONTEXT_LOCAL_PROGRESS ):
  case( CPX_CALLBACKCONTEXT_GLOBAL_PROGRESS ): {
   // local or global progress- - - - - - - - - - - - - - - - - - - - - - - -
   // check upper / lower bounds and in case stop

   // the values of CPLEX lack the constant of the objective, which the
   // cutoffs have
   double solv , bndv;
   CPXcallbackgetinfodbl( context , CPXCALLBACKINFO_BEST_SOL , & solv );
   CPXcallbackgetinfodbl( context , CPXCALLBACKINFO_BEST_BND , & bndv );
   solv += constant_value;
   bndv += constant_value;

   if( get_objsense() == 1 ) {
    // a minimization problem: solv is upper bound and bndv is lower bound
    if( solv >= 1e+75 )
     solv = Inf< double >();

    if( bndv <= - 1e+75 )
     bndv = -Inf< double >();

    if( ( bndv >= up_cut_off() ) || ( solv <= lw_cut_off() ) ) {
     f_cutoff_stop = true;
     CPXcallbackabort( context );
     }
    }
   else {
    // a maximization problem: solv is lower bound and bndv is upper bound
    if( solv <= -1e+75 )
     solv = -Inf< double >();

    if( bndv >= 1e+75 )
     bndv = Inf< double >();

    if( ( solv >= up_cut_off() ) || ( bndv <= lw_cut_off() ) ) {
     f_cutoff_stop = true;
     CPXcallbackabort( context );
     }
    }
   break;
   }

  case( CPX_CALLBACKCONTEXT_RELAXATION ): {
   // a relaxation has been solved- - - - - - - - - - - - - - - - - - - - - -
   if( ! ( CutSepPar & 3 ) )  // but we don't do user cut separation
    break;                    // nothing to do

   CPXLONG depth;             // find the depth of the current node
   #if CPX_VERSION <= 12090000
    if( CPXcallbackgetinfolong( context , CPXCALLBACKINFO_NODECOUNT ,
				& depth ) )
   #else
    if( CPXcallbackgetinfolong( context , CPXCALLBACKINFO_NODEDEPTH ,
				& depth ) )
   #endif
     throw( std::runtime_error(
                "CPXMILPSolver: unable to get the depth with "
                "CPXcallbackgetinfolong()" ) );

   // if we are at a depth for which separation is not enabled
   if( ( ( ! depth ) && ( ! ( CutSepPar & 1 ) ) ) ||
       ( depth && ( ! ( CutSepPar & 2 ) ) ) )
    break;                    // nothing to do

   // this is a critical section where different CPLEX threads may compete
   // for access to the Block: ensure mutual exclusion
   std::unique_lock< std::mutex > cb_lock( f_callback_mutex );

   // ensure no interference from other threads (except CPLEX ones) by also
   // lock()-ing the Block
   // (both are given back also if an exception comes first)
   BlockLock lck( f_Block , f_id );
   if( ! lck )
    throw( std::runtime_error(
               "CPXMILPSolver: unable to lock the Block" ) );

   // get the solution of the relaxation
   std::vector< double > x( numcols );
   if( CPXcallbackgetrelaxationpoint( context , x.data() , 0 , numcols - 1 ,
				      nullptr ) )
    throw( std::runtime_error(
               "CPXMILPSolver: unable to get the solution with "
               "CPXcallbackgetrelaxationpoint()" ) );

   // write it in the Variable of the Block
   MILPSolver::write_var_solution( x );

   // now perform the user cut separation with the right Configuration
   std::vector< int > rmatbeg;
   std::vector< int > rmatind;
   std::vector< double > rmatval;
   std::vector< double > rhs;
   std::vector< char > sense;
   perform_separation( get_cfg( depth ? 1 : 0 ) ,
		       rmatbeg , rmatind , rmatval , rhs , sense );
   lck.unlock();  // unlock the Block

   // critical section ends here, release the mutex
   cb_lock.unlock();

   // if any user cut was generated, add them
   if( ! rmatbeg.empty() ) {
    auto md = ( CutSepPar >> 3 ) & 3;
    std::vector< int > purgeable( rhs.size() ,
				  md == 0 ? CPX_USECUT_FILTER
				          : ( md == 1 ? CPX_USECUT_PURGE
				                      : CPX_USECUT_FORCE )
				  );
    std::vector< int > local( rhs.size() , 0 );
    if( CPXcallbackaddusercuts( context , rhs.size() , rmatind.size() ,
				rhs.data() , sense.data() , rmatbeg.data() ,
				rmatind.data() , rmatval.data() ,
				purgeable.data() , local.data() ) )
     throw( std::logic_error(
                "CPXMILPSolver: problem in CPXcallbackaddusercuts" ) );
    }

   break;
   }

  case( CPX_CALLBACKCONTEXT_CANDIDATE ): {
   // a feasible solution has been found- - - - - - - - - - - - - - - - - - -
   if( ! ( CutSepPar & 4 ) )  // but we don't do lazy constraint separation
    break;                    // nothing to do

   // this is a critical section where different CPLEX threads may compete
   // for access to the Block: ensure mutual exclusion
   std::unique_lock< std::mutex > cb_lock( f_callback_mutex );

   // ensure no interference from other threads (except CPLEX ones) by also
   // lock()-ing the Block
   // (both are given back also if an exception comes first)
   BlockLock lck( f_Block , f_id );
   if( ! lck )
    throw( std::runtime_error(
               "CPXMILPSolver: unable to lock the Block" ) );

   // get the feasible solution
   std::vector< double > x( numcols );
   if( CPXcallbackgetcandidatepoint( context , x.data() , 0 , numcols - 1 ,
				     nullptr ) )
    throw( std::runtime_error(
               "CPXMILPSolver: unable to get the solution with "
               "CPXcallbackgetcandidatepoint()" ) );

   // write it in the Variable of the Block
   MILPSolver::write_var_solution( x );

   // now perform the lazy constraint separation with the right Configuration
   std::vector< int > rmatbeg;
   std::vector< int > rmatind;
   std::vector< double > rmatval;
   std::vector< double > rhs;
   std::vector< char > sense;
   perform_separation( get_cfg( 2 ) ,
		       rmatbeg , rmatind , rmatval , rhs , sense );
   lck.unlock();  // unlock the Block

   // critical section ends here, release the mutex
   cb_lock.unlock();

   // if any lazy constraint was generated, add them
   if( ! rmatbeg.empty() )
    if( CPXcallbackrejectcandidate( context , rhs.size() , rmatind.size() ,
				    rhs.data() , sense.data() ,
				    rmatbeg.data() , rmatind.data() ,
				    rmatval.data() ) )
     throw( std::logic_error(
                "CPXMILPSolver: problem in CPXcallbackrejectcandidate" ) );
   }
  }  // end( main switch )- - - - - - - - - - - - - - - - - - - - - - - - - -
     // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 return( 0 );
 }

/*--------------------------------------------------------------------------*/

 int CPXMILPSolver::get_nodes( void ) const
{
 return( CPXgetnodecnt( env , lp ) );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::get_explored_nodes( void ) const
{
 int n_nodes = 0;

 switch( sol_status ) {
  case( kUnbounded ):  
  case( kInfeasible ):
  case( kOK ):
  case( kStopIter ):
  case( kStopTime ):
    n_nodes = get_nodes();
    break;
  
  case( kUnEval ): 
  /* It is possible that during the execution of a callback we would like
   * to retrieve the number of nodes explored so far. */
    if( f_callback_set ) {
    // The callback is set
      if( current_context() != nullptr ) {
        CPXcallbackgetinfoint( current_context() , CPXCALLBACKINFO_NODECOUNT ,
                               & n_nodes );
        break;
      }
      else
        throw( std::runtime_error(
                   "CPXMILPSolver: could not determine current context "
                   "of callback function" ) );
    }
    else
      throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
        "number of explored nodes during the optimization." ) );

  default:
    // This should never happen
    throw( std::runtime_error(
               "CPXMILPSolver: sol_status must be set to retrieve "
               "process information" ) );
  }
 
 return( n_nodes );
 }

/*--------------------------------------------------------------------------*/

long CPXMILPSolver::get_left_nodes( void ) const
{
 CPXLONG n_nodes = 0;

 switch( sol_status ) {
  case( kUnbounded ):  
  case( kInfeasible ):
  case( kOK ):
  case( kStopIter ):
  case( kStopTime ):
    n_nodes = CPXgetnodeleftcnt( env, lp );
    break;
  
  case( kUnEval ): 
  /* It is possible that during the execution of a callback we would like
   * to retrieve the number of nodes explored so far. */
    if( f_callback_set ) {
    // The callback is set
      if( current_context() != nullptr ) {
        CPXcallbackgetinfolong( current_context() , CPXCALLBACKINFO_NODESLEFT ,
                                & n_nodes );
        break;
      }
      else
        throw( std::runtime_error(
                   "CPXMILPSolver: could not determine current context "
                   "of callback function" ) );
    }
    else
      throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
        "number of nodes to explore during the optimization." ) );

  default:
    // This should never happen
    throw( std::runtime_error(
               "CPXMILPSolver: sol_status must be set to retrieve "
               "process information" ) );
  }
 
 return( n_nodes );
 }

/*--------------------------------------------------------------------------*/

bool CPXMILPSolver::has_feasible_sol( void )
{
 bool feasible_sol = 0;

 switch( sol_status ) {
  case( kUnbounded ):  
  case( kOK ):
  case( kStopIter ):
  case( kStopTime ):
    feasible_sol = is_var_feasible();
    break;
  
  case( kUnEval ): 
  /* It is possible that during the execution of a callback we would like
   * to retrieve the number of nodes explored so far. */
    if( f_callback_set ) {
    // The callback is set
      if( current_context() != nullptr ) {
        int feasible;
        CPXcallbackgetinfoint( current_context() , CPXCALLBACKINFO_FEASIBLE ,
                               & feasible );
        feasible_sol = bool( feasible );
        break;
      }
      else
        throw( std::runtime_error(
                   "CPXMILPSolver: could not determine current context "
                   "of callback function" ) );
    }
    else
      throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
        "feasibility of the problem during the optimization." ) );

  default:
    // This should never happen
    throw( std::runtime_error(
               "CPXMILPSolver: sol_status must be set to retrieve "
               "process information" ) );
  }
 
 return( feasible_sol );
 }

/*--------------------------------------------------------------------------*/

double CPXMILPSolver::get_runtime( void ) const
{
 double runtime = 0;
 double current_time;

 CPXgettime( env , & current_time );
 runtime = current_time - starting_time;
 
 return( runtime );
 }

/*--------------------------------------------------------------------------*/

long CPXMILPSolver::get_id_node( void ) const
{
  CPXLONG id_node = -1;

  switch( sol_status ) {
   case( kUnEval ): 
   /* This method can be called only during the execution of the callback. */
     if( f_callback_set ) {
     // The callback is set
      switch( current_context_id() ) {
       case( CPX_CALLBACKCONTEXT_RELAXATION ) :
       case( CPX_CALLBACKCONTEXT_BRANCHING ) :
       case( CPX_CALLBACKCONTEXT_CANDIDATE ) :
        if( current_context() != nullptr ) {
         CPXcallbackgetinfolong( current_context() , CPXCALLBACKINFO_NODEUID ,
                                 & id_node );
         break;
         }
        else
         throw( std::runtime_error(
                    "CPXMILPSolver: could not determine current context "
                    "of callback function" ) );
       
       default:
        // If the callback is invoked in a situation where there is no
        // current node, then the query produces an error.
        throw( std::runtime_error(
                   "CPXMILPSolver: could not query current node from "
                   "CPX_CONTEXT "
         + std::to_string( current_context_id() ) ) );
      }
     }
     else
       throw( std::runtime_error(
                 "CPXMILPSolver: the callback must be set to retrieve "
         "current node in branch and bound algorithm." ) );

    break; // case( kUnEval )
 
   default:
     // This should never happen
     throw( std::runtime_error(
                "CPXMILPSolver: sol_status must be set to retrieve "
                "process information" ) );
   }
  
  return( id_node );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::add_mip_starts( 
  std::vector< std::vector<int> > varidxs, 
  std::vector< std::vector<double> > varvalues )
{
 // Get number of starts
 int nstarts = varidxs.size();

 // Prepare CPLEX structures
 int nzcnt = 0;
 std::vector< int > beg( nstarts , 0 );  // where each MIP start begins
 std::vector< int > idxs;
 std::vector< double > val;

 // Loop over each MIP start
 for ( int i = 0; i < nstarts; ++i ) {
  // Update beg vector
  beg[ i ] = nzcnt;

  // Add all nonzeros of current mip start
  nzcnt += varidxs[ i ].size();
  val.insert( val.end(), varvalues[ i ].begin(), varvalues[ i ].end() );

  // the indices of the base are those of CPLEX
  idxs.insert( idxs.end(), varidxs[ i ].begin(), varidxs[ i ].end() );
  }

 // all the starts at once
 if( nstarts &&
     CPXaddmipstarts( env , lp , nstarts , nzcnt , beg.data() ,
                      idxs.data() , val.data() , nullptr , nullptr ) )
  throw( std::runtime_error(
             "CPXMILPSolver::add_mip_starts: unable to add the MIP starts" ) );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::perform_separation( Configuration * cfg ,
					std::vector< int > & rmatbeg ,
					std::vector< int > & rmatind ,
					std::vector< double > & rmatval ,
					std::vector< double > & rhs ,
					std::vector< char > & sense )
{
 // note: we assume the Block to have been lock()-ed already and the solution
 //       (be it from the relaxation or feasible) to have been written in the
 //       Variable of the Block
 //
 // since the Block is lock()-ed we assume that we can freely work with the
 // Modification list as no-one has a reason to change it

 // the rows to give: those just separated and those of the pool
 std::vector< const FRowConstraint * > rows;
 separate_in_callback( cfg , rows );

 if( rows.empty() )        // nothing to give
  return;

 rmatbeg.push_back( 0 );   // first element of rmatbeg is fixed

 // add all the rows to the matrix, one by one
 for( auto con : rows ) {
  if( auto f = con->get_function() ) {
   auto * lf = memo_cast< const LinearFunction * >( f );
   if( ! lf )
    throw( std::invalid_argument(
               "CPXMILPSolver: the Constraint is not linear" ) );

   auto nzcnt = lf->get_num_active_var();
   auto sz = rmatind.size();
   rmatind.resize( sz + nzcnt );
   rmatval.resize( sz + nzcnt );

   // get the coefficients to fill the matrix
   auto iit = rmatind.begin() + sz;
   auto vit = rmatval.begin() + sz;
   for( auto & el : lf->get_v_var() ) {
    *(iit++) = index_of_variable( el.first );
    *(vit++) = el.second * constraints_weight( el.first , con );
    }

   // get the bounds
   auto con_lhs = con->get_lhs();
   auto con_rhs = con->get_rhs();

   if( con_lhs == con_rhs ) {
    sense.push_back( 'E' );
    rhs.push_back( con_rhs );
    }
   else if( con_lhs == -Inf< double >() ) {
    sense.push_back( 'L' );
    rhs.push_back( con_rhs );
    }
   else if( con_rhs == Inf< double >() ) {
    sense.push_back( 'G' );
    rhs.push_back( con_lhs );
    }
   else {
    // kludge: the added constraint is ranged LHS <= lf( x ) <= RHS, but
    // CPLEX does not allow cuts to be ranged: hence, separately add
    // the two constraints lf( x ) >= LHS and lf( x ) <= RHS
    sense.push_back( 'G' );
    rhs.push_back( con_lhs );
    auto nsz = rmatind.size();
    rmatbeg.push_back( nsz );
    sense.push_back( 'L' );
    rhs.push_back( con_rhs );
    rmatind.resize( nsz + nzcnt );
    std::copy( rmatind.begin() + sz , rmatind.begin() + nsz ,
               rmatind.begin() + nsz );
    rmatval.resize( nsz + nzcnt );
    std::copy( rmatval.begin() + sz , rmatval.begin() + nsz ,
               rmatval.begin() + nsz );
    }

   rmatbeg.push_back( rmatind.size() );
   }
  }  // end( for each row )

 }  // end( CPXMILPSolver::perform_separation )

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::cpx_int_par_map( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ): return( - CPXPARAM_MIP_Limits_Nodes );
  case( intMaxSol ):  return( CPXPARAM_MIP_Pool_Capacity );
  case( intLogVerb ): return( CPXPARAM_ScreenOutput );
  case( intMaxThread ): return( CPXPARAM_Threads );
  }

 // CPLEX parameters
 if( ( par >= intFirstCPLEXPar ) && ( par < intLastAlgParCPXS ) ) {
  int cplex_par = SMSpp_to_CPLEX_int_pars[ par - intFirstCPLEXPar ];

  // both int and long CPLEX parameters are handled as SMS++ int parameters
  int type;
  CPXgetparamtype( env , cplex_par , & type );

  if( type == CPX_PARAMTYPE_INT )
   return( cplex_par );
  else
   if( type == CPX_PARAMTYPE_LONG )
    return( - cplex_par );
   else
    throw( std::invalid_argument(
               "CPXMILPSolver::set_par: " + std::to_string( par ) +
               " is not a int/long CPLEX parameter" ) );
  }

 return( 0 );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::cpx_dbl_par_map( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ): return( CPXPARAM_TimeLimit );
  case( dblRelAcc ):  return( CPXPARAM_MIP_Tolerances_MIPGap );
  case( dblAbsAcc ):  return( CPXPARAM_MIP_Tolerances_AbsMIPGap );
  case( dblRAccSol ): return( CPXPARAM_MIP_Pool_RelGap );
  case( dblAAccSol ): return( CPXPARAM_MIP_Pool_AbsGap );
  case( dblFAccSol ): return( CPXPARAM_Simplex_Tolerances_Feasibility );
  case( dblIntFeasTol ): return( CPXPARAM_MIP_Tolerances_Integrality );
  }

 if( ( par >= dblFirstCPLEXPar ) && ( par < dblLastAlgParCPXS ) )
  return( SMSpp_to_CPLEX_dbl_pars[ par - dblFirstCPLEXPar ] );

 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/

void CPXMILPSolver::set_par( idx_type par , int value )
{
 // intCutSepPar is now handled by MILPSolver base (the CutSepPar member
 // is inherited, and the base read_lock / write lock policy in compute()
 // uses it to decide the Block locking). The base will be called below.

 // mirror intLogVerb into MILPSolver::log_verbosity (for the LP cut
 // separation loop logging) before letting CPLEX consume it through the
 // mapping below
 if( par == intLogVerb )
  log_verbosity = value;

 if( int cp = cpx_int_par_map( par ) ) {
  if( ! has_par( env , std::abs( cp ) ) )
   return;
  if( cp > 0 )
   CPXsetintparam( env , cp , value );
  else
   CPXsetlongparam( env , - cp , value );
  return;
  }

 MILPRelaxationSolver::set_par( par, value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void CPXMILPSolver::set_par( idx_type par , double value )
{
 // Solver parameters explicitly mapped in CPLEX
 switch( par ) {
  case( dblUpCutOff ): UpCutOff = value; return;
  case( dblLwCutOff ): LwCutOff = value; return;
  }

 if( int cp = cpx_dbl_par_map( par ) ) {
  if( ! has_par( env , cp ) )
   return;
  // a value out of the range of the parameter (an infinite or a negative
  // time limit, say) is taken as the nearest end of the range: CPLEX would
  // refuse it and keep the previous one; a parameter without range (the
  // objective limits and cutoffs) is reported by CPLEX with mn == mx == 0
  double dflt , mn , mx;
  if( ( ! CPXinfodblparam( env , cp , & dflt , & mn , & mx ) ) &&
      ( mn < mx ) )
   value = std::clamp( value , mn , mx );
  CPXsetdblparam( env , cp , value );
  return;
  }

 MILPRelaxationSolver::set_par( par , value );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void CPXMILPSolver::set_par( idx_type par , std::string && value )
{
 // set the solver log to a specific file
 if( par == strLogFileName ) {
  CPXsetlogfilename( env , value.c_str() , "a" );
  return;
 }

 // CPLEX parameters
 if( ( par >= strFirstCPLEXPar ) && ( par < strLastAlgParCPXS ) ) {
  int cplex_par = SMSpp_to_CPLEX_str_pars[ par - strFirstCPLEXPar ];
  if( ! has_par( env , cplex_par ) )
   return;
  CPXsetstrparam( env , cplex_par , value.c_str() );
  return;
  }

 MILPRelaxationSolver::set_par( par, std::move( value ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void CPXMILPSolver::set_par( idx_type par , std::vector< int > && value )
{
 if( par == vintCutSepCfgInd ) {
  CutSepCfgInd = std::move( value );
  return;
  }

 // MILPSolver and its ancestors have no set_par( std::vector< int > ),
 // so avoid calling it
 // MILPSolver::set_par( par, std::move( value ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void CPXMILPSolver::set_par( idx_type par ,
			     std::vector< std::string > && value )
{
 if( par == vstrConfigDBFName ) {
  auto sz = value.size();
  // delete existing Configuration with index larger than the new size
  for( Index i = sz ; i < v_ConfigDB.size() ; ++i )
   delete v_ConfigDB[ i ];
  // resize the Configuration DB: if the new size is larger than the
  // old ones, the new Configuration defaut to nullptr
  v_ConfigDB.resize( sz , nullptr );
  // resize the configuration names: this makes the next step easier, as
  // any non-existing element will be an empty string and therefore not
  // equal to en existing one unless the existing is empty as well, but
  // this implies that the Configuration is nullptr so it works
  ConfigDBFName.resize( sz );
  // for each new configuration check if the filename is the same as
  // the existing one: if so leave the existing one, otherwise
  // substitute it with a newly loaded one
  for( Index i = 0 ; i < sz ; ++i )
   if( ConfigDBFName[ i ] != value[ i ] ) {
    delete v_ConfigDB[ i ];
    v_ConfigDB[ i ] = Configuration::deserialize( value[ i ] );
    }
  // finally store the new names in place of the existing ones
  ConfigDBFName = std::move( value );
  return;
  }

 // MILPSolver and its ancestors have no
 // set_par( std::vector< std::string > ), so avoid calling it
 // MILPSolver::set_par( par, std::move( value ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type CPXMILPSolver::get_num_int_par( void ) const {
 return( MILPRelaxationSolver::get_num_int_par()
	 + intLastAlgParCPXS - intLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type CPXMILPSolver::get_num_dbl_par( void ) const {
 return( MILPRelaxationSolver::get_num_dbl_par()
	 + dblLastAlgParCPXS - dblLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type CPXMILPSolver::get_num_str_par( void ) const {
 return( MILPRelaxationSolver::get_num_str_par()
	 + strLastAlgParCPXS - strLastAlgParMRS );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type CPXMILPSolver::get_num_vint_par( void ) const {
 return( MILPSolver::get_num_vint_par()
	 + vintLastAlgParCPXS - vintLastAlgParMILP );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Solver::idx_type CPXMILPSolver::get_num_vstr_par( void ) const {
 return( MILPSolver::get_num_vstr_par()
	 + vstrLastAlgParCPXS - vstrLastAlgParMILP );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::get_dflt_int_par( idx_type par ) const
{
 // intCutSepPar is now handled by MILPSolver base

 if( int cp = cpx_int_par_map( par ) ) {
  if( cp > 0 ) {
   int value;
   CPXinfointparam( env , cp , & value , nullptr , nullptr );
   return( value );
   }
  else {
   CPXLONG value;
   CPXinfolongparam( env , - cp , & value , nullptr , nullptr );
   return( ( int ) value );
   }
  }

 return( MILPRelaxationSolver::get_dflt_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double CPXMILPSolver::get_dflt_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( Inf< double >() );
  case( dblLwCutOff ): return( -Inf< double >() );
  }

 if( int cp = cpx_dbl_par_map( par ) ) {
  double value;
  CPXinfodblparam( env , cp , & value , nullptr , nullptr );
  return( value );
  }

 return( MILPRelaxationSolver::get_dflt_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & CPXMILPSolver::get_dflt_str_par( idx_type par ) const
{
 // the defaults are read the first time they are asked for, under a lock
 // so that Solver in different threads can ask for them together
 static std::mutex mutex;
 std::lock_guard< std::mutex > lock( mutex );
 static std::vector< std::string > value( strLastAlgParCPXS -
					  strFirstCPLEXPar );

 if( ( par >= strFirstCPLEXPar ) && ( par < strLastAlgParCPXS ) ) {
  auto i = par - strFirstCPLEXPar;
  if( value[ i ].empty() ) {
   value[ i ].assign( CPX_STR_PARAM_MAX , '\0' );
   CPXinfostrparam( env , SMSpp_to_CPLEX_str_pars[ i ] , value[ i ].data() );
   value[ i ].resize( std::strlen( value[ i ].c_str() ) );
   }

  return( value[ i ] );
  }

 return( MILPRelaxationSolver::get_dflt_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< int > & CPXMILPSolver::get_dflt_vint_par( idx_type par )
 const
{
 static std::vector< int > _empty;
 if( par == vintCutSepCfgInd )
  return( _empty );

 return( MILPSolver::get_dflt_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< std::string > & CPXMILPSolver::get_dflt_vstr_par(
							idx_type par ) const
{
 static std::vector< std::string > _empty;
 if( par == vstrConfigDBFName )
  return( _empty );

 return( MILPSolver::get_dflt_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

int CPXMILPSolver::get_int_par( idx_type par ) const
{
 // intCutSepPar is now handled by MILPSolver base

 if( int cp = cpx_int_par_map( par ) ) {
  if( cp > 0 ) {
   int value;
   CPXgetintparam( env , cp , & value );
   return( value );
   }
  else {
   CPXLONG value;
   CPXgetlongparam( env , - cp , & value );
   return( ( int ) value );
   }
  }

 return( MILPRelaxationSolver::get_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double CPXMILPSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblUpCutOff ): return( UpCutOff );
  case( dblLwCutOff ): return( LwCutOff );
  }

 if( int cp = cpx_dbl_par_map( par ) ) {
  double value;
  CPXgetdblparam( env , cp , & value );
  return( value );
  }

 return( MILPRelaxationSolver::get_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & CPXMILPSolver::get_str_par( idx_type par ) const
{
 static thread_local std::string value;

 if( ( par >= strFirstCPLEXPar ) && ( par < strLastAlgParCPXS ) ) {
  int cplex_par = SMSpp_to_CPLEX_str_pars[ par - strFirstCPLEXPar ];
  value.assign( CPX_STR_PARAM_MAX , '\0' );
  CPXgetstrparam( env , cplex_par , value.data() );
  value.resize( std::strlen( value.c_str() ) );
  return( value );
  }

 return( MILPRelaxationSolver::get_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::vector< int > & CPXMILPSolver::get_vint_par( idx_type par ) const
{
 if( par == vintCutSepCfgInd )
  return( CutSepCfgInd );

 return( MILPSolver::get_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::vector< std::string > & CPXMILPSolver::get_vstr_par( idx_type par )
 const
{
 if( par == vstrConfigDBFName )
  return( ConfigDBFName );

 return( MILPSolver::get_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type CPXMILPSolver::int_par_str2idx(
					     const std::string & name ) const
{
 // intCutSepPar is now handled by MILPSolver::int_par_str2idx()

 /* In CPXMILPSolver::*_par_str2idx() methods we check with MILPSolver first
  * to hide the ugly warning that CPXgetparamnum() shows when a parameter name
  * is not found. */

 idx_type idx = MILPRelaxationSolver::int_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // CPLEX parameters
 int cplex_par;
 if( ! CPXgetparamnum( env , name.c_str() , & cplex_par ) ) {
  auto it = lower_bound( CPLEX_to_SMSpp_int_pars.begin() ,
                         CPLEX_to_SMSpp_int_pars.end() ,
                         std::make_pair( cplex_par , 0 ) );
  return( it->second );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & CPXMILPSolver::int_par_idx2str( idx_type idx ) const
{
 // intCutSepPar is now handled by MILPSolver::int_par_idx2str() (via the
 // fall-through at the end of this method)

 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;

 if( ( idx >= intFirstCPLEXPar ) && ( idx < intLastAlgParCPXS ) ) {
  int cplex_par = SMSpp_to_CPLEX_int_pars[ idx - intFirstCPLEXPar ];
  par_name.assign( CPX_STR_PARAM_MAX , '\0' );
  #if CPX_VERSION < 12090000
   CPXgetparamname( env , cplex_par, par_name.data() );
  #else
   CPXgetparamhiername( env , cplex_par, par_name.data() );
  #endif
  par_name.resize( std::strlen( par_name.c_str() ) );
  return( par_name );
  }

 return( MILPRelaxationSolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type CPXMILPSolver::dbl_par_str2idx( const std::string & name )
 const
{
 /* In CPXMILPSolver::*_par_str2idx() methods we check with MILPSolver first
  * to hide the ugly warning that CPXgetparamnum() shows when a parameter name
  * is not found. */

 idx_type idx = MILPRelaxationSolver::dbl_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // CPLEX parameters
 int cplex_par;
 if( ! CPXgetparamnum( env , name.c_str() , & cplex_par ) ) {
  auto it = lower_bound( CPLEX_to_SMSpp_dbl_pars.begin() ,
                         CPLEX_to_SMSpp_dbl_pars.end() ,
                         std::make_pair( cplex_par , 0 ) );
  return( it->second );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & CPXMILPSolver::dbl_par_idx2str( idx_type idx ) const
{
 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;

 if( ( idx >= dblFirstCPLEXPar ) && ( idx < dblLastAlgParCPXS ) ) {
  int cplex_par = SMSpp_to_CPLEX_dbl_pars[ idx - dblFirstCPLEXPar ];
  par_name.assign( CPX_STR_PARAM_MAX , '\0' );
  #if CPX_VERSION < 12090000
   CPXgetparamname( env , cplex_par , par_name.data() );
  #else
   CPXgetparamhiername( env , cplex_par , par_name.data() );
  #endif
  par_name.resize( std::strlen( par_name.c_str() ) );
  return( par_name );
  }

 return( MILPRelaxationSolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type CPXMILPSolver::str_par_str2idx( const std::string & name )
 const
{
 /* In CPXMILPSolver::*_par_str2idx() methods we check with MILPSolver first
  * to hide the ugly warning that CPXgetparamnum() shows when a parameter name
  * is not found. */

 idx_type idx = MILPRelaxationSolver::str_par_str2idx( name );
 if( idx < Inf< idx_type >() )
  return( idx );

 // CPLEX parameters
 int cplex_par;
 if( ! CPXgetparamnum( env , name.c_str() , & cplex_par ) ) {
  auto it = lower_bound( CPLEX_to_SMSpp_str_pars.begin() ,
                         CPLEX_to_SMSpp_str_pars.end() ,
                         std::make_pair( cplex_par , 0 ) );
  return( it->second );
  }

 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & CPXMILPSolver::str_par_idx2str( idx_type idx ) const
{
 // note: the string is one per thread, and the result has to be used
 //       immediately after the call (prior to any other call to
 //       int_par_idx2str() in the same thread)
 static thread_local std::string par_name;

 if( ( idx >= strFirstCPLEXPar ) && ( idx < strLastAlgParCPXS ) ) {
  int cplex_par = SMSpp_to_CPLEX_str_pars[ idx - strFirstCPLEXPar ];
  par_name.assign( CPX_STR_PARAM_MAX , '\0' );
  #if CPX_VERSION < 12090000
   CPXgetparamname( env , cplex_par , par_name.data() );
  #else
   CPXgetparamhiername( env , cplex_par , par_name.data() );
  #endif
  par_name.resize( std::strlen( par_name.c_str() ) );
  return( par_name );
  }

 return( MILPRelaxationSolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type CPXMILPSolver::vint_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vintCutSepCfgInd" )
  return( vintCutSepCfgInd );

 return( MILPSolver::vint_par_str2idx( name ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & CPXMILPSolver::vint_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vintCutSepCfgInd";
 if( idx == vintCutSepCfgInd )
  return( _pars );

 return( MILPSolver::vint_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type CPXMILPSolver::vstr_par_str2idx(
					     const std::string & name ) const
{
 if( name == "vstrConfigDBFName" )
  return( vstrConfigDBFName );

 return( MILPSolver::vstr_par_str2idx( name ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

const std::string & CPXMILPSolver::vstr_par_idx2str( idx_type idx ) const
{
 static const std::string _pars = "vstrConfigDBFName";
 if( idx == vstrConfigDBFName )
  return( _pars );

 return( MILPSolver::vstr_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

#ifdef MILPSolver_DEBUG

void CPXMILPSolver::check_status( void )
{
 auto tmp = CPXgetnumcols( env , lp );
 if( numcols != tmp )
  DEBUG_LOG( "numcols is " << numcols << " but CPXgetnumcols() returns "
	     << tmp << std::endl );

 tmp = CPXgetnumrows( env , lp );
 if( numrows != tmp )
  DEBUG_LOG( "numrows is " << numrows << " but CPXgetnumrows() returns "
	     << tmp << std::endl );

 tmp = CPXgetnumbin( env , lp ) + CPXgetnumint( env , lp );
 if( int_vars != tmp )
  DEBUG_LOG( "int_vars is " << int_vars << " but CPLEX has actually "
	     << tmp << " integer variables" << std::endl );

 MILPSolver::check_status();
 }

#endif

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE METHODS OF THE CLASS ------------------------*/
/*----------------------------------------------------------------------------

void CPXMILPSolver::reload_constraint( const LinearFunction * lf )
{
 // note: this is called in response to a FunctionMod, which means that
 // while the coefficients of the LinearFunction change, their number do
 // not; hence the set of nonzeros does not change. thus, IF WE WERE SURE
 // THAT NO Variable HAVE BEEN REMOVED TO THE CONSTRAINT, this would be
 // simple because we would just have to look at the Variable that are
 // currently active. unfortunately, this is not true because Modification
 // are managed asynchronously with the model changes, and therefore it is
 // possible that some Variable that are in the Constraint for CPXMILPSolver
 // (have a nonzero coefficient) may no longer be in the LinearFunction.
 // this may lead to some coefficients to mistakenly remain nonzero after
 // the call
 //
 // however, if this is the case then there is a Modification in the queue
 // following the one that caused this call where the Variable are removed
 // from the LinearFunction. during the management of that Modification the
 // erroneous nonzero coefficients will be zeroed
 
 auto nv = lf->get_num_active_var();
 if( ! nv )  // but this was an empty Constraint (?)
  return;    // so nothing changes

 if( nv > Index( numcols ) )  // check if some variables have been defined
  nv = numcols;               // that have not yet been added to the matrix

 std::vector< double > vals;
 vals.reserve( nv );
 std::vector< int > cols;
 cols.reserve( nv );
 auto row = index_of_constraint( static_cast< const FRowConstraint * >(
						      lf->get_Observer() ) );
 if( row == Inf< int >() )  // the constraint is not (yet?) there
  return;

 std::vector< int > rows( nv , row );

 for( auto & var : lf->get_v_var() )
  if( auto idx = index_of_variable( var.first ) ; idx < Inf< int >() ) {
   cols.push_back( idx );
   vals.push_back( var.second * constraints_weight( var.first ,
    static_cast< const FRowConstraint * >( lf->get_Observer() ) ) );
   }

 CPXchgcoeflist( env , lp , cols.size() , rows.data() , cols.data() ,
		 vals.data() );
 }

------------------------------------------------------------------------------

void CPXMILPSolver::reload_objective( Function * f )
{
 // note: this is called in response to a FunctionMod, which means that
 // while the coefficients of the LinearFunction change, their number do
 // not; hence the set of nonzeros does not change. thus, IF WE WERE SURE
 // THAT NO Variable HAVE BEEN REMOVED TO THE CONSTRAINT, this would be
 // simple because we would just have to look at the Variable that are
 // currently active. unfortunately, this is not true because Modification
 // are managed asynchronously with the model changes, and therefore it is
 // possible that some Variable that are in the Objective for CPXMILPSolver
 // (have a nonzero coefficient) may no longer be in the LinearFunction.
 // this may lead to some coefficients to mistakenly remain nonzero after
 // the call
 //
 // however, if this is the case then there is a Modification in the queue
 // following the one that caused this call where the Variable are removed
 // from the LinearFunction. during the management of that Modification the
 // erroneous nonzero coefficients will be zeroed

 const double w = objective_weight( f );
 auto nv = f->get_num_active_var();
 if( ! nv )  // but this was an empty Objective (?)
  return;    // so nothing changes

 if( nv > Index( numcols ) )  // check if some variables have been defined
  nv = numcols;               // that have not yet been added to the matrix

 std::vector< int > indices;
 indices.reserve( nv );
 std::vector< double > values;
 values.reserve( nv );

 if( auto lf = memo_cast< const LinearFunction * >( f ) ) {
  for( auto & el : lf->get_v_var() )
   if( auto idx = index_of_variable( el.first ) ; idx < Inf< int >() ) {
    indices.push_back( idx );
    values.push_back( w * el.second );
    }

  CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );

  update_problem_type( false );
  return;
  }

 if( auto * qf = memo_cast< const DQuadFunction * >( f ) ) {
  for( auto & el : qf->get_v_var() )
   if( auto idx = index_of_variable( std::get< 0 >( el ) ) ;
       idx < Inf< int >() ) {
    // linear coefficients can be changed all at once with CPXchgobj
    indices.push_back( idx );
    values.push_back( w * std::get< 1 >( el ) );
    // quadratic coefficients need be changed one at a time
    CPXchgqpcoef( env , lp , idx , idx , 2 * w * std::get< 2 >( el ) );
    }

  CPXchgobj( env , lp , indices.size() , indices.data() , values.data() );
  
  update_problem_type( true );
  return;
  }

 // this should never happen
 throw( std::invalid_argument( "Unknown type of Objective Function" ) );

 }  // end( CPXMILPSolver::reload_objective )

----------------------------------------------------------------------------*/

void CPXMILPSolver::update_problem_type( bool quad )
{
 // CPLEX does not retype LP <-> QP / MILP <-> MIQP on the fly when the
 // objective gains or loses a quadratic term, so we drive the transition
 // explicitly through CPXchgprobtype.

 if( ! quad ) {
  switch( CPXgetprobtype( env , lp ) ) {
   case( CPXPROB_LP ):
   case( CPXPROB_MILP ):
   case( CPXPROB_FIXEDMILP ): break;
   case( CPXPROB_QP ):        CPXchgprobtype( env , lp , CPXPROB_LP );
                              break;
   case( CPXPROB_MIQP ):      CPXchgprobtype( env , lp , CPXPROB_MILP );
                              break;
   case( CPXPROB_FIXEDMIQP ): CPXchgprobtype( env , lp , CPXPROB_FIXEDMILP );
                              break;
   case( CPXPROB_QCP ):       // a QCP has a quadratic Objective or not, the
   case( CPXPROB_MIQCP ):     // type being the same
                              break;
   default: throw( std::runtime_error( "Wrong CPLEX problem type" ) );
   }
  return;
  }

 switch( CPXgetprobtype( env , lp ) ) {
  case( CPXPROB_LP ):   CPXchgprobtype( env , lp , CPXPROB_QP ); break;
  case( CPXPROB_MILP ): CPXchgprobtype( env , lp , CPXPROB_MIQP ); break;
  case( CPXPROB_FIXEDMILP ): CPXchgprobtype( env , lp , CPXPROB_FIXEDMIQP );
                             break;
  case( CPXPROB_QP ):
  case( CPXPROB_MIQP ):
  case( CPXPROB_FIXEDMIQP ):
  case( CPXPROB_QCP ):
  case( CPXPROB_MIQCP ): break;
  default: throw( std::runtime_error( "Wrong CPLEX problem type" ) );
  }
 }

/*--------------------------------------------------------------------------*/

Configuration * CPXMILPSolver::get_cfg( Index ci ) const
{
 if( ci >= CutSepCfgInd.size() )
  return( nullptr );
 auto dbi = CutSepCfgInd[ ci ];
 if( ( dbi < 0 ) || ( Index( dbi ) >= v_ConfigDB.size() ) )
  return( nullptr );
 return( v_ConfigDB[ dbi ] );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::generate_qobj_matrix( std::vector< int > & qmatbeg ,
			  std::vector< int > & qmatcnt ,
			  std::vector< int > & qmatind ,
			  std::vector< double > & qmatval )
{
 // The +1 is needed by generic interface
 qmatbeg.resize( numcols + 1, 0 );
 qmatbeg[ numcols ] = numnnzq;

 qmatcnt.resize( numcols, 0 );

 // In MILPSolver we are storing the strictly upper triangular part of the 
 // matrix. IN CPLEX we need to pass the entire matrix, so we will have 
 // a number of coefficients equal to the diagonal ones + 2 * nonzero 
 // elements of the upper triangular part.
 //int numq_coeff = numcols + 2 * numnnzq;
 //qmatind.resize( numq_coeff, 0 );
 //qmatval.resize( numq_coeff, 0);

 // Scan all the possible variables index
 for( int j = 0 ; j < numcols ; j++ ) {
  // Update qmatbeg with the results found in the previous iteration
  if( j > 0)
    qmatbeg[ j ] = qmatbeg[ j - 1 ] + qmatcnt[ j - 1];

  // Search for the quadratic terms x_k*x_h having k equal to j
  auto it_row = find( ndq_rowind.begin() , ndq_rowind.end() , j );

  while( it_row != ndq_rowind.end() ) {
    int pos = it_row - ndq_rowind.begin();
    int var2_ind = ndq_colind[ pos ]; // collect h
    double q_coeff = ndq_objective[ pos ];
    
    // Update count for variable j
    qmatcnt[ j ]++;
    
    qmatval.push_back( q_coeff );
    qmatind.push_back( var2_ind );

    // Search for the next occurrence of j
    it_row = find( it_row + 1 , ndq_rowind.end() , j );
  }

  // Now search for the quadratic terms x_k*x_h having h equal to j
  auto it_col = find( ndq_colind.begin() , ndq_colind.end() , j );

  while( it_col != ndq_colind.end() ) {
    int pos = it_col - ndq_colind.begin();
    int var2_ind = ndq_rowind[ pos ]; // collect h
    double q_coeff = ndq_objective[ pos ];
    
    // Update count for variable j
    qmatcnt[ j ]++;
    
    qmatval.push_back( q_coeff );
    qmatind.push_back( var2_ind );

    // Search for the next occurrence of j
    it_col = find( it_col + 1 , ndq_colind.end() , j );
  }

  // Lastly, search if the diagonal term is non zero
  if( q_objective[ j ] != 0 ) {
    // Update count for variable j
    qmatcnt[ j ]++;

    qmatval.push_back( 2 * q_objective[ j ] );
    qmatind.push_back( j );
   }
  } // end( main loop )
 } // end( CPXMILPSolver::generate_qobj_matrix )

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::generate_qcon_matrix( std::vector< int > & qidx1 ,
			  std::vector< int > & qidx2 ,
			  std::vector< double > & qcoeff ,
        Index row,
        bool lin_null )
{
 qcon_triplets( q_part[ row ] , qidx1 , qidx2 , qcoeff , lin_null );
 }

/*--------------------------------------------------------------------------*/

void CPXMILPSolver::qcon_triplets(
                             const std::map< mat_indices , double > & qmat ,
                             std::vector< int > & qidx1 ,
                             std::vector< int > & qidx2 ,
                             std::vector< double > & qcoeff , bool lin_null )
{
 qidx1.clear();
 qidx2.clear();
 qcoeff.clear();
 qidx1.reserve( qmat.size() );
 qidx2.reserve( qmat.size() );
 qcoeff.reserve( qmat.size() );
 for( const auto & [ jk , q ] : qmat ) {
  qidx1.push_back( jk.first );
  qidx2.push_back( jk.second );
  qcoeff.push_back( lin_null ? q : - q );
  }
 }

/*--------------------------------------------------------------------------*/

double CPXMILPSolver::evaluate_dual_qcon( Index row ,
                                          const std::vector< double > & x_sol )
{
 const int qcon_idx = cpx_quad_con_aux[ row ];
 if( qcon_idx == -1 )
  throw( std::logic_error( "CPXMILPSolver::evaluate_dual_qcon: row " +
                           std::to_string( row ) + " is not quadratic" ) );

 // the quadratic constraint as CPLEX has it: a first call with no space
 // gives the sizes, as minus the surpluses
 int linnz , quadnz , linsurplus , quadsurplus;
 double rhs;
 char sense;
 CPXgetqconstr( env , lp , & linnz , & quadnz , & rhs , & sense , nullptr ,
                nullptr , 0 , & linsurplus , nullptr , nullptr , nullptr , 0 ,
                & quadsurplus , qcon_idx );
 const int linspace = std::max( 0 , - linsurplus );
 const int quadspace = std::max( 0 , - quadsurplus );
 std::vector< int > linind( linspace ) , quadrow( quadspace ) ,
                    quadcol( quadspace );
 std::vector< double > linval( linspace ) , quadval( quadspace );
 if( CPXgetqconstr( env , lp , & linnz , & quadnz , & rhs , & sense ,
                    linind.data() , linval.data() , linspace , & linsurplus ,
                    quadrow.data() , quadcol.data() , quadval.data() ,
                    quadspace , & quadsurplus , qcon_idx ) )
  throw( std::runtime_error( "CPXMILPSolver::evaluate_dual_qcon: unable to "
                             "get the quadratic constraint of row " +
                             std::to_string( row ) ) );

 // the gradient of the constraint at x_sol
 std::vector< double > grad( x_sol.size() , 0 );
 for( int k = 0 ; k < linnz ; ++k )
  grad[ linind[ k ] ] += linval[ k ];
 for( int k = 0 ; k < quadnz ; ++k ) {
  grad[ quadrow[ k ] ] += quadval[ k ] * x_sol[ quadcol[ k ] ];
  grad[ quadcol[ k ] ] += quadval[ k ] * x_sol[ quadrow[ k ] ];
  }

 // the dual slack of the constraint is its multiplier times the gradient,
 // which is read on the component of the gradient largest in absolute value
 int nz , surplus;
 std::vector< int > ind( x_sol.size() );
 std::vector< double > val( x_sol.size() );
 if( CPXgetqconstrdslack( env , lp , qcon_idx , & nz , ind.data() ,
                          val.data() , int( ind.size() ) , & surplus ) )
  throw( std::runtime_error( "CPXMILPSolver::evaluate_dual_qcon: unable to "
                             "get the dual slack of row " +
                             std::to_string( row ) ) );

 int best = -1;
 double largest = 0;
 for( int k = 0 ; k < nz ; ++k )
  if( std::abs( grad[ ind[ k ] ] ) > largest ) {
   largest = std::abs( grad[ ind[ k ] ] );
   best = k;
   }

 return( ( best < 0 ) ? 0 : val[ best ] / grad[ ind[ best ] ] );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- End File CPXMILPSolver.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
