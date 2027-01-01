/*--------------------------------------------------------------------------*/
/*-------------------------- File test_farkas.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Main for testing the infeasibility certificate of the :MILPSolver
 *
 * When a Block is infeasible a Solver may provide a Farkas certificate, the
 * dual ray proving that no feasible point exists, which is what a Benders
 * scheme turns into a feasibility cut. Each :MILPSolver reads it from its own
 * solver, whose sign convention is its own: Gurobi hands out FARKASDUAL with
 * the sign opposite to that of its optimal duals, SCIP likewise, CPLEX and
 * HiGHS are meant to already agree. Whoever consumes the certificate,
 * however, reads it off the Constraint with the very same code that reads the
 * optimal duals, and therefore needs the two to agree: a certificate that
 * arrives with the wrong sign is a cut in the wrong direction, which is worse
 * than no cut at all.
 *
 * This is what is checked here, on a linear program small enough that its
 * certificate is unique up to a positive factor. The same rows are given
 * twice, once with a right-hand side that makes the program feasible and once
 * with one that makes it infeasible; every :MILPSolver of LPPar-farkas.txt
 * that is in the build is asked, with the parameters given there, for the
 * optimal duals of the former and for the certificate of the latter, and the
 * two must have the same sign on the same row. The check thus needs to know
 * no solver's convention, only that a solver keeps one.
 *
 * The same two instances are also solved as a maximization, max - x - y,
 * whose optimal duals are in the convention of a maximization [see
 * RowConstraint], opposite to those of the minimization: the certificate,
 * which does not depend on the Objective, has to be written in the same
 * convention, and so has to change sign with them; the value a solver
 * gives for it, where it gives one, has to stay positive.
 *
 * The program is
 *
 *     min  x + y  s.t.  2x + y >= 3 ,  x + 2y >= 3 ,  x + y <= u ,  x , y >= 0
 *
 * with u = 3 in the feasible instance, whose optimum is x = y = 1, and u = 7/5
 * in the infeasible one. It is written this way on purpose: a certificate is
 * a ray of the dual simplex, and so it exists only where the infeasibility is
 * proved by the simplex. Were the two sides of a single variable to conflict,
 * every solver would see the empty domain by bound propagation alone and stop
 * before the first LP iteration, with no dual basis to build the ray from.
 * Here the activity bounds conclude nothing, u bounding each variable by 7/5
 * and the largest activity of the first row being 21/5, above its 3; the
 * infeasibility only shows as a combination, a third of the first row plus a
 * third of the second giving x + y >= 2 against x + y <= 7/5.
 *
 * The solvers that state they have no certificate to give are reported and
 * skipped, that being a legitimate answer: the infeasibility may have been
 * proved by the presolve, with no dual basis to build a ray from. So are
 * those that stop at a limit on the infeasible instance and state that they
 * have no certificate, as a solver whose infeasibility criterion is a
 * heuristic one does (PIQPMILPSolver with a PIQP up to 0.6.4): having
 * proved nothing, they have nothing to give, while any other status of the
 * infeasible instance is a failure. HiGHS is the exception, as it computes
 * a certificate whenever it has none at hand: it is in LPPar-farkas.txt
 * with the simplex method and with the interior point method, and has to
 * give one with both.
 *
 * Two more properties are checked on a second program, the same one with the
 * third row made two-sided and the two variables given an explicit box, so
 * that the certificate has to live on rows and bounds alike.
 *
 * The first is that the certificate is a certificate, i.e. that its value is
 * positive: summing \f$ - \pi_i b_i \f$ over rows and bounds, each taken on
 * the side its multiplier points at (they reach the Constraint negated, see
 * MILPSolver::write_dual_solution()), must give a positive number, that being
 * what proves the program infeasible and what a feasibility cut cuts away.
 * The one-sided program cannot see this: with one side infinite the side rule
 * is never exercised, so a consumer picking the wrong one is never caught.
 *
 * The second is that the certificate does not depend on the Objective. An
 * infeasibility certificate is a statement about the constraint system alone,
 * so giving the same program two different Objectives must leave the ray
 * unchanged up to the positive factor each solver is free to scale it by.
 * The multipliers of the columns are those of the ray, \f$ - A' y \f$, and
 * not the reduced costs of an optimal dual point, \f$ c - A' y \f$.
 *
 * Finally, the unbounded side of the same interface is checked on a convex
 * QP whose Hessian is singular,
 *
 *     min  ( x - y )^2 - x - y  s.t.  x + y >= 1 ,  x , y >= 0
 *
 * which goes to minus infinity along ( 1 , 1 ). Where a Solver reports it
 * unbounded and has a ray to give, the ray written in the Variable must be
 * one, i.e. H d = 0, c' d < 0 and d in the recession cone of the
 * constraints; a Solver that gives no ray, or that does not tell this QP
 * from a bounded one, is reported and not failed, this being a check of the
 * rays and not of the QP solvers. The parameters for this QP are those of
 * QPPar-farkas.txt where they differ from those of LPPar-farkas.txt, and the
 * :MILPSolver there that LPPar-farkas.txt does not have, which do not detect
 * the infeasibility of the linear programs above (ProxQPMILPSolver, whose
 * dense backend stops at its iteration limit on them), are only checked on
 * this QP. PIQPMILPSolver, in LPPar-farkas.txt, gives the certificates
 * with a PIQP after 0.6.4, while 0.6.4 stops at its iteration limit on the
 * infeasible programs and is reported as above.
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
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

#include "AbstractBlock.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "QuadFunction.h"

#include "BlockSolverConfig.h"

#include "MILPSolver.h"
#include "test_common.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- CONSTANTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the :MILPSolver of the linear programs, with their parameters, each
/// skipped if it is not in the Solver factory

static const std::string LPConfig = "LPPar-farkas.txt";

/// the parameters of the :MILPSolver for the QP where they differ from those
/// of LPConfig, and the :MILPSolver whose ray only is checked, as they do not
/// tell the infeasible program of the certificates from one they cannot solve

static const std::string QPConfig = "QPPar-farkas.txt";

/// the :MILPSolver that has to give a certificate with all its parameters

static const std::string Certifying = "HiGHSMILPSolver";

/// a dual value below this in absolute terms is taken to be zero

static constexpr double Eps = 1e-9;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// builds the program of the file comment with the given right-hand side
/** Every Farkas certificate of the infeasible instance is a positive multiple
 * of ( 1/3 , 1/3 , 1 ): whichever way a solver scales it, the sign of each
 * component is determined, and so the comparison against the optimal duals of
 * the feasible instance is well posed. */

static AbstractBlock * build( double u ,
                              std::vector< FRowConstraint > * & rows ,
                              bool max = false )
{
 auto ab = new OwnBlock();

 auto x = new std::vector< ColVariable >( 2 );
 for( auto & v : *x ) {
  v.set_type( ColVariable::kContinuous );
  v.is_positive( true );
  }
 ab->add_static_variable( *x , "x" );
 owned( ab->get_static_variable_groups() , x );

 rows = new std::vector< FRowConstraint >( 3 );

 // 2x + y >= 3
 (*rows)[ 0 ].set_function( new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , 2.0 ) ,
    std::make_pair( &(*x)[ 1 ] , 1.0 ) } ) );
 (*rows)[ 0 ].set_lhs( 3 );
 (*rows)[ 0 ].set_rhs( Inf< double >() );

 // x + 2y >= 3
 (*rows)[ 1 ].set_function( new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , 1.0 ) ,
    std::make_pair( &(*x)[ 1 ] , 2.0 ) } ) );
 (*rows)[ 1 ].set_lhs( 3 );
 (*rows)[ 1 ].set_rhs( Inf< double >() );

 // x + y <= u
 (*rows)[ 2 ].set_function( new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , 1.0 ) ,
    std::make_pair( &(*x)[ 1 ] , 1.0 ) } ) );
 (*rows)[ 2 ].set_lhs( -Inf< double >() );
 (*rows)[ 2 ].set_rhs( u );

 for( auto & c : *rows )
  c.set_Block( ab );

 ab->add_static_constraint( *rows , "rows" );
 owned( ab->get_static_constraint_groups() , rows );

 auto obj = new FRealObjective( ab , new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , max ? -1.0 : 1.0 ) ,
    std::make_pair( &(*x)[ 1 ] , max ? -1.0 : 1.0 ) } ) );
 obj->set_sense( max ? Objective::eMax : Objective::eMin );
 ab->set_objective( obj );

 ab->generate_abstract_variables();
 ab->generate_abstract_constraints();
 ab->generate_objective();

 return( ab );
 }

/*--------------------------------------------------------------------------*/

/// builds the same program with the third row two-sided and a box on x and y
/** The rows are those of build(), save that the third is stated as
 * \f$ -u \leq x + y \leq u \f$, and each variable carries a BoxConstraint
 * \f$ 0 \leq x_j \leq 2 \f$ rather than being declared non-negative: the
 * certificate then has to be read off two-sided rows and bounds, each on the
 * side its multiplier points at, which is what the one-sided program cannot
 * exercise.
 *
 * \p cost is the coefficient the Objective gives to both variables, and is
 * there only to be changed: no certificate may depend on it. */

static AbstractBlock * build_boxed( double u , double cost ,
                                    std::vector< FRowConstraint > * & rows ,
                                    std::vector< BoxConstraint > * & bounds )
{
 auto ab = new OwnBlock();

 auto x = new std::vector< ColVariable >( 2 );
 for( auto & v : *x )
  v.set_type( ColVariable::kContinuous );
 ab->add_static_variable( *x , "x" );
 owned( ab->get_static_variable_groups() , x );

 bounds = new std::vector< BoxConstraint >( 2 );
 for( unsigned int j = 0 ; j < 2 ; ++j ) {
  (*bounds)[ j ].set_variable( &(*x)[ j ] );
  (*bounds)[ j ].set_lhs( 0 );
  (*bounds)[ j ].set_rhs( 2 );
  (*bounds)[ j ].set_Block( ab );
  }
 ab->add_static_constraint( *bounds , "bounds" );
 owned( ab->get_static_constraint_groups() , bounds );

 rows = new std::vector< FRowConstraint >( 3 );

 // 2x + y >= 3
 (*rows)[ 0 ].set_function( new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , 2.0 ) ,
    std::make_pair( &(*x)[ 1 ] , 1.0 ) } ) );
 (*rows)[ 0 ].set_lhs( 3 );
 (*rows)[ 0 ].set_rhs( Inf< double >() );

 // x + 2y >= 3
 (*rows)[ 1 ].set_function( new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , 1.0 ) ,
    std::make_pair( &(*x)[ 1 ] , 2.0 ) } ) );
 (*rows)[ 1 ].set_lhs( 3 );
 (*rows)[ 1 ].set_rhs( Inf< double >() );

 // -u <= x + y <= u, the two-sided one
 (*rows)[ 2 ].set_function( new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , 1.0 ) ,
    std::make_pair( &(*x)[ 1 ] , 1.0 ) } ) );
 (*rows)[ 2 ].set_lhs( -u );
 (*rows)[ 2 ].set_rhs( u );

 for( auto & c : *rows )
  c.set_Block( ab );

 ab->add_static_constraint( *rows , "rows" );
 owned( ab->get_static_constraint_groups() , rows );

 auto obj = new FRealObjective( ab , new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , cost ) ,
    std::make_pair( &(*x)[ 1 ] , cost ) } ) );
 obj->set_sense( Objective::eMin );
 ab->set_objective( obj );

 ab->generate_abstract_variables();
 ab->generate_abstract_constraints();
 ab->generate_objective();

 return( ab );
 }

/*--------------------------------------------------------------------------*/

/// builds the unbounded QP of the file comment

static AbstractBlock * build_unbounded( std::vector< ColVariable > * & x )
{
 auto ab = new OwnBlock();

 x = new std::vector< ColVariable >( 2 );
 for( auto & v : *x ) {
  v.set_type( ColVariable::kContinuous );
  v.is_positive( true );
  }
 ab->add_static_variable( *x , "x" );
 owned( ab->get_static_variable_groups() , x );

 // x + y >= 1
 auto rows = new std::vector< FRowConstraint >( 1 );
 (*rows)[ 0 ].set_function( new LinearFunction(
  { std::make_pair( &(*x)[ 0 ] , 1.0 ) ,
    std::make_pair( &(*x)[ 1 ] , 1.0 ) } ) );
 (*rows)[ 0 ].set_lhs( 1 );
 (*rows)[ 0 ].set_rhs( Inf< double >() );
 (*rows)[ 0 ].set_Block( ab );
 ab->add_static_constraint( *rows , "rows" );
 owned( ab->get_static_constraint_groups() , rows );

 // x^2 + y^2 - 2xy - x - y
 QuadFunction::v_coeff_triple diag = { { &(*x)[ 0 ] , -1 , 1 } ,
				       { &(*x)[ 1 ] , -1 , 1 } };
 QuadFunction::v_off_diag_term offdiag = { { 1 , 0 , -2 } };
 auto obj = new FRealObjective( ab , new QuadFunction( std::move( diag ) ,
						     std::move( offdiag ) ) );
 obj->set_sense( Objective::eMin );
 ab->set_objective( obj );

 ab->generate_abstract_variables();
 ab->generate_abstract_constraints();
 ab->generate_objective();

 return( ab );
 }

/*--------------------------------------------------------------------------*/

/// checks the ray the Solver gives on the unbounded QP of the file comment
/** Returns false only if the Solver gives a ray that is not one. */

static bool check_ray( Solver * solver , const std::string & name )
{
 bool passed = true;
 std::cout << std::left << std::setw( 16 ) << name << " unbounded:";

 std::vector< ColVariable > * ux;
 auto unbounded = build_unbounded( ux );
 bool registered = true;
 try { unbounded->register_Solver( solver ); }
 catch( const std::exception & e ) {
  registered = false;
  std::cout << " the QP is refused: " << e.what() << std::endl;
  }

 if( registered ) {
  int ustatus = Solver::kError;
  try { ustatus = solver->compute(); }
  catch( const std::exception & e ) {
   std::cout << " the QP is refused: " << e.what();
   }

  auto cda = dynamic_cast< CDASolver * >( solver );
  bool has = false;
  if( ustatus == Solver::kUnbounded )
   try { has = cda && cda->has_var_direction(); }
   catch( const std::exception & e ) {
    std::cout << " has_var_direction() throws: " << e.what();
    passed = false;
    }

  if( ustatus != Solver::kUnbounded )
   std::cout << " not reported unbounded (status " << ustatus << ")";
  else
   if( ! has )
    std::cout << " has no ray to give";
   else {
    cda->get_var_direction();
    double d0 = (*ux)[ 0 ].get_value();
    double d1 = (*ux)[ 1 ].get_value();
    const double scale = std::max( std::abs( d0 ) , std::abs( d1 ) );
    std::cout << " ray ( " << d0 << " , " << d1 << " )";
    if( scale <= Eps ) {
     std::cout << " -> KO, the ray is zero";
     passed = false;
     }
    else {
     // scaled to unit infinity norm: H d = 2 ( d0 - d1 , d1 - d0 ),
     // c' d = - d0 - d1, and the recession cone is d0 + d1 >= 0, d >= 0
     d0 /= scale;
     d1 /= scale;
     const double tol = 1e-6;
     if( std::abs( d0 - d1 ) > tol ) {
      std::cout << " -> KO, H d is not zero";
      passed = false;
      }
     else if( - d0 - d1 >= - tol ) {
      std::cout << " -> KO, c' d is not negative";
      passed = false;
      }
     else if( ( d0 < - tol ) || ( d1 < - tol ) ) {
      std::cout << " -> KO, d leaves the bounds";
      passed = false;
      }
     else
      std::cout << " -> OK";
     }
    }

  std::cout << std::endl;
  unbounded->unregister_Solver( solver );
  }
 delete unbounded;

 return( passed );
 }

/*--------------------------------------------------------------------------*/

/// the value of the certificate written in the given Constraints
/** Sums \f$ - \pi_i b_i \f$ over the given rows and bounds, each taken on
 * the side the sign of its multiplier points at: a multiplier reaches the
 * Constraint negated, so a non-positive one belongs to the left-hand side and
 * a positive one to the right-hand side. An infinite side carries no
 * information and is skipped, the multiplier of a side that constrains
 * nothing being zero. */

template< typename T >
static double certificate_value( const std::vector< T > & constraints )
{
 double value = 0;

 for( const auto & c : constraints ) {
  const auto dual = c.get_dual();
  if( dual == 0 )
   continue;

  const auto b = ( dual > 0 ) ? c.get_rhs() : c.get_lhs();
  if( ( b <= -Inf< double >() ) || ( b >= Inf< double >() ) )
   continue;

  value -= dual * b;
  }

 return( value );
 }

/*--------------------------------------------------------------------------*/

/// the sign of \p v, zero when it is below the threshold

static int sgn( double v )
{
 if( v >  Eps ) return(  1 );
 if( v < -Eps ) return( -1 );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/// the BlockSolverConfig in the file fn

static BlockSolverConfig * read_bsc( const std::string & fn )
{
 auto c = Configuration::deserialize( fn );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c );
 if( ! bsc ) {
  delete c;
  throw( std::runtime_error( "test_farkas: " + fn +
                             " is not a BlockSolverConfig" ) );
  }
 return( bsc );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- MAIN ------------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 bool all_passed = true;
 bool any_solver = false;

 // the sign the first row's multiplier has in the certificate, as agreed on
 // by the solvers seen so far; Inf marks "nobody has spoken yet"
 int agreed_sign = 0;
 std::string agreed_by;

 std::unique_ptr< BlockSolverConfig > lp( read_bsc( LPConfig ) );
 std::unique_ptr< BlockSolverConfig > qp( read_bsc( QPConfig ) );

 // the ComputeConfig of the :MILPSolver sname for the QP, if any
 const auto qp_cfg = [ & ]( const std::string & sname ) -> ComputeConfig * {
  for( Block::Index j = 0 ; j < qp->num_ComputeConfig() ; ++j )
   if( qp->get_SolverName( j ) == sname )
    return( qp->get_SolverConfig( j ) );
  return( nullptr );
  };

 std::map< std::string , int > seen;  // how many times each one is there

 for( Block::Index i = 0 ; i < lp->num_ComputeConfig() ; ++i ) {
  const auto sname = lp->get_SolverName( i );
  if( ! Solver::has_Solver( sname ) )
   continue;                 // this one is not in the build, nothing to say
  auto solver = Solver::new_Solver( sname );
  any_solver = true;
  if( auto cfg = lp->get_SolverConfig( i ) )
   solver->set_ComputeConfig( cfg );

  // a :MILPSolver there twice is told apart by its number
  const auto k = seen[ sname ]++;
  const std::string name = k ? sname + "#" + std::to_string( k + 1 )
                             : sname;
  const bool must = ( sname == Certifying );

  std::cout << std::left << std::setw( 16 ) << name;

  // the feasible instance, whose optimum is x = y = 1 - - - - - - - - - - -

  std::vector< FRowConstraint > * frows;
  auto feasible = build( 3 , frows );
  feasible->register_Solver( solver );

  auto status = solver->compute();
  int solution_sign = 0;

  if( status != Solver::kOK )
   std::cout << " the feasible instance is not solved (status "
             << status << ")";
  else {
   auto cda = dynamic_cast< CDASolver * >( solver );
   try {
    if( cda && cda->has_dual_solution() ) {
     cda->get_dual_solution();
     solution_sign = sgn( (*frows)[ 0 ].get_dual() );
     }
    }
   catch( const std::exception & e ) {
    std::cout << " the optimal duals are refused: " << e.what();
    }
   }

  feasible->unregister_Solver( solver );
  delete feasible;

  if( ! solution_sign ) {
   std::cout << " no optimal dual on the binding row, nothing to compare"
             << std::endl;
   all_passed = false;
   delete solver;
   continue;
   }

  // the infeasible instance - - - - - - - - - - - - - - - - - - - - - - - -

  std::vector< FRowConstraint > * irows;
  auto infeasible = build( 1.4 , irows );
  infeasible->register_Solver( solver );

  status = solver->compute();

  // a solve stopped at a limit has proved nothing: it is a legitimate
  // answer if the Solver states that it has no certificate to give
  const bool stopped = ( status == Solver::kStopIter ) ||
                       ( status == Solver::kStopTime );
  bool stopped_has = false;
  if( stopped && ( ! must ) )
   try {
    auto cda = dynamic_cast< CDASolver * >( solver );
    stopped_has = cda && cda->has_dual_direction();
    }
   catch( const std::exception & ) { stopped_has = true; }

  if( stopped && ( ! must ) && ( ! stopped_has ) )
   std::cout << " stops before proving the instance infeasible (status "
             << status << ") and has no certificate to give" << std::endl;
  else if( status != Solver::kInfeasible ) {
   std::cout << " does not report the instance as infeasible (status "
             << status << ")" << std::endl;
   all_passed = false;
   }
  else {
   auto cda = dynamic_cast< CDASolver * >( solver );

   bool has = false;
   try { has = cda && cda->has_dual_direction(); }
   catch( const std::exception & e ) {
    std::cout << " has_dual_direction() throws: " << e.what() << std::endl;
    all_passed = false;
    }

   if( ! has && must ) {
    std::cout << " has no certificate to give -> KO" << std::endl;
    all_passed = false;
    }
   else if( ! has )
    // a legitimate answer: without a dual basis there is no ray to give
    std::cout << " has no certificate to give" << std::endl;
   else {
    cda->get_dual_direction();

    const auto d0 = (*irows)[ 0 ].get_dual();
    const auto d1 = (*irows)[ 1 ].get_dual();
    const auto d2 = (*irows)[ 2 ].get_dual();

    if( ( ! sgn( d0 ) ) && ( ! sgn( d1 ) ) && ( ! sgn( d2 ) ) ) {
     std::cout << " gives an all-zero certificate" << std::endl;
     all_passed = false;
     }
    else {
     std::cout << " certificate ( " << std::showpos << std::setw( 9 ) << d0
               << " , " << std::setw( 9 ) << d1
               << " , " << std::setw( 9 ) << d2 << std::noshowpos << " )";

     // the certificate must have, on the same row, the sign the optimal dual
     // has: whoever reads it does so with the same code
     if( sgn( d0 ) != solution_sign ) {
      std::cout << " -> KO, the sign is not that of the optimal dual";
      all_passed = false;
      }
     else if( agreed_sign && ( sgn( d0 ) != agreed_sign ) ) {
      std::cout << " -> KO, it disagrees with " << agreed_by;
      all_passed = false;
      }
     else {
      if( ! agreed_sign ) { agreed_sign = sgn( d0 ); agreed_by = name; }
      std::cout << " -> OK";
      }

     std::cout << std::endl;
     }
    }
   }

  infeasible->unregister_Solver( solver );
  delete infeasible;

  // the same as a maximization: max - x - y has the same optimum, whose
  // duals are in the convention of a maximization, the opposite sign of
  // those of the minimization, and so must the certificate be - - - - - - -

  {
   std::vector< FRowConstraint > * mrows;
   int max_sign = 0;
   auto mfeas = build( 3 , mrows , true );
   mfeas->register_Solver( solver );
   auto cda = dynamic_cast< CDASolver * >( solver );
   try {
    if( ( solver->compute() == Solver::kOK ) && cda &&
	cda->has_dual_solution() ) {
     cda->get_dual_solution();
     max_sign = sgn( (*mrows)[ 0 ].get_dual() );
     }
    }
   catch( const std::exception & ) {}
   mfeas->unregister_Solver( solver );
   delete mfeas;

   auto minf = build( 1.4 , mrows , true );
   minf->register_Solver( solver );
   bool has = false;
   try {
    has = ( solver->compute() == Solver::kInfeasible ) && cda &&
          cda->has_dual_direction();
    }
   catch( const std::exception & ) {}
   if( max_sign && has ) {
    cda->get_dual_direction();
    const auto d0 = (*mrows)[ 0 ].get_dual();
    std::cout << std::left << std::setw( 16 ) << name << " max: certificate "
	      << std::showpos << d0 << std::noshowpos;
    if( ( max_sign != - solution_sign ) || ( sgn( d0 ) != max_sign ) ) {
     std::cout << " -> KO, the sign is not that of the optimal dual "
	       << max_sign;
     all_passed = false;
     }
    else
     std::cout << " -> OK";
    // the value the solver gives for its certificate is that of the
    // constraint system alone, and so it is positive whatever the sense
    if( cda->has_dual_direction_value() ) {
     const auto v = cda->get_dual_direction_value();
     std::cout << ", value " << v;
     if( v <= Eps ) {
      std::cout << " -> KO, a certificate has to be positive";
      all_passed = false;
      }
     else
      std::cout << " -> OK";
     }
    std::cout << std::endl;
    }
   minf->unregister_Solver( solver );
   delete minf;
   }

  // the two-sided program: is the certificate a certificate? - - - - - - - -

  auto ray_of = [ & ]( double cost , std::vector< double > & ray ,
		       double & value ) -> bool {
   std::vector< FRowConstraint > * brows;
   std::vector< BoxConstraint > * bbnds;
   auto boxed = build_boxed( 1.4 , cost , brows , bbnds );
   boxed->register_Solver( solver );

   bool got = false;
   if( solver->compute() == Solver::kInfeasible ) {
    auto cda = dynamic_cast< CDASolver * >( solver );
    bool has = false;
    try { has = cda && cda->has_dual_direction(); }
    catch( const std::exception & ) {}

    if( has ) {
     cda->get_dual_direction();

     ray.clear();
     for( const auto & c : *brows )
      ray.push_back( c.get_dual() );
     for( const auto & c : *bbnds )
      ray.push_back( c.get_dual() );

     value = certificate_value( *brows ) + certificate_value( *bbnds );
     got = true;
     }
    }

   boxed->unregister_Solver( solver );
   delete boxed;
   return( got );
   };

  std::cout << std::left << std::setw( 16 ) << name << " two-sided:";

  std::vector< double > ray;
  double value = 0;

  if( ! ray_of( 1.0 , ray , value ) ) {
   std::cout << " no certificate to give" << ( must ? " -> KO" : "" )
             << std::endl;
   if( must )
    all_passed = false;
   }
  else {
   std::cout << " value " << value;

   if( value <= Eps ) {
    std::cout << " -> KO, a certificate has to be positive";
    all_passed = false;
    }
   else
    std::cout << " -> OK";

   /* The multipliers of a ray are tied to one another: the multiplier of
    * the bound of each column is minus the combination of the rows through
    * that column. In the sign convention the Constraints carry (they hold
    * the multipliers negated) this reads
    *
    *     b_j + sum_i a_ij d_i = 0
    *
    * which holds whichever of the rays the solver happens to return, and is
    * what the reduced costs of an optimal dual point, c - A' y, do not
    * satisfy: the Objective has no part in a certificate. */
   {
    // the coefficient of column j in row i, as build_boxed() states them
    static const double a[ 3 ][ 2 ] = { { 2 , 1 } , { 1 , 2 } , { 1 , 1 } };

    double worst = 0;
    for( std::size_t j = 0 ; j < 2 ; ++j ) {
     double sum = ray[ 3 + j ];
     for( std::size_t i = 0 ; i < 3 ; ++i )
      sum += a[ i ][ j ] * ray[ i ];
     worst = std::max( worst , std::abs( sum ) );
     }

    if( worst > 1e-6 ) {
     std::cout << ", the columns are off by " << worst << " -> KO";
     all_passed = false;
     }
    else
     std::cout << ", the columns are the ray's -> OK";
    }

   std::cout << std::endl;
   }

  // the unbounded QP: is the ray a ray? - - - - - - - - - - - - - - - - - -

  // the parameters for the certificates may not solve a QP
  if( auto cfg = qp_cfg( sname ) )
   solver->set_ComputeConfig( cfg );

  all_passed &= check_ray( solver , name );

  delete solver;
  }

 // the :MILPSolver of the QP alone, whose ray only is checked
 for( Block::Index j = 0 ; j < qp->num_ComputeConfig() ; ++j ) {
  const auto & name = qp->get_SolverName( j );
  if( seen.count( name ) || ( ! Solver::has_Solver( name ) ) )
   continue;
  auto solver = Solver::new_Solver( name );
  any_solver = true;
  if( auto cfg = qp->get_SolverConfig( j ) )
   solver->set_ComputeConfig( cfg );
  all_passed &= check_ray( solver , name );
  delete solver;
  }

 if( ! any_solver ) {
  std::cout << "no :MILPSolver in this build, nothing to check" << std::endl;
  return( 0 );
  }

 if( all_passed )
  std::cout << "All tests passed!!" << std::endl;
 else
  std::cout << "Shit happened!!" << std::endl;

 return( all_passed ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- File test_farkas.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
