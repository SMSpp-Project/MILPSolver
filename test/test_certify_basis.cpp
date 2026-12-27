/*--------------------------------------------------------------------------*/
/*---------------------- File test_certify_basis.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks intCertifyBasis on a sequence of LPs that differ only in the sides
 * of the rows and in the bounds of the columns:
 *
 *     min ( max )  +- c x
 *     s.t.         b_i <= A_i x            ( i even )
 *                  b_i <= A_i x <= b_i + 3 ( i odd )
 *                  0 <= x_j <= u_j
 *
 * with A >= 0, c > 0 and the data drawn by a fixed generator. Each Solver of
 * LPPar-certify.txt that is in the factory is attached to the LP; the first
 * one is the reference, solved with the default parameters, and the others
 * have intCertifyBasis on [see LPCfg-certify.txt]. At each of the steps some
 * b_i and some u_j move, all the Solver are computed, and each Solver that
 * is not the reference has to return either kOK, with the optimal value of
 * the reference and a solution that is feasible and has that value, or,
 * at the steps with a cutoff, kCutOff with a bound not beyond the optimum:
 * at every other step the cutoff is set half a unit before the optimum of
 * the reference, so that a basis that is no longer primal feasible can
 * answer by its dual bound. A HiGHSMILPSolver, GRBMILPSolver or
 * CPXMILPSolver with intCertifyBasis has to answer some of the steps without
 * solving [see get_num_certified()], any other none, and no Solver may
 * answer more steps than it has been computed. The test is
 * skipped (exit status 77) if the build has fewer than two of the Solver.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "MILPSolver.h"

#include "OneVarConstraint.h"

#include "test_common.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

static constexpr int NCols = 12;    ///< columns of the LP
static constexpr int NRows = 6;     ///< rows of the LP
static constexpr int NSteps = 300;  ///< changes of the data

/// a linear congruential generator, so that every machine draws the same
static double draw( std::uint64_t & seed ) {
 seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
 return( double( seed >> 11 ) / double( 1ULL << 53 ) );
 }

/*--------------------------------------------------------------------------*/

/// reads LPPar-certify.txt, with the Solver this build has
static BlockSolverConfig * get_bsc( void )
{
 const std::string fn = "LPPar-certify.txt";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                       Configuration::deserialize( fn ) );
 if( ! bsc ) {
  std::cerr << "Error: " << fn << " is not a BlockSolverConfig" << std::endl;
  exit( 1 );
  }
 Block::Index avail = 0;
 for( Block::Index i = 0 ; i < bsc->num_ComputeConfig() ; ++i )
  if( Solver::has_Solver( bsc->get_SolverName( i ) ) )
   ++avail;
 keep_available_Solvers( bsc , fn , std::max< Block::Index >( avail , 2 ) );
 return( bsc );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 int failures = 0;

 for( const bool min : { true , false } ) {
  const std::string sense = min ? "(min)" : "(max)";
  auto bsc = get_bsc();
  std::uint64_t seed = 20261212;

  // the LP- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  auto lp = new OwnBlock;
  auto & x = * new std::vector< ColVariable >( NCols );
  lp->add_static_variable( x , "x" );
  owned( lp->get_static_variable_groups() , & x );

  std::vector< double > cost( NCols );
  for( auto & c : cost )
   c = 1 + 4 * draw( seed );

  auto & box = * new std::vector< BoxConstraint >( NCols );
  for( int j = 0 ; j < NCols ; ++j ) {
   box[ j ].set_variable( & x[ j ] );
   box[ j ].set_lhs( 0 );
   box[ j ].set_rhs( 10 );
   }
  lp->add_static_constraint( box , "box" );
  owned( lp->get_static_constraint_groups() , & box );

  std::vector< std::vector< double > > a( NRows ,
                                          std::vector< double >( NCols , 0 ) );
  auto & row = * new std::vector< FRowConstraint >( NRows );
  for( int i = 0 ; i < NRows ; ++i ) {
   LinearFunction::v_coeff_pair coeffs;
   for( int j = 0 ; j < NCols ; ++j )
    if( ( draw( seed ) < 0.5 ) || ( j == i ) ) {
     a[ i ][ j ] = 0.5 + 1.5 * draw( seed );
     coeffs.emplace_back( & x[ j ] , a[ i ][ j ] );
     }
   row[ i ].set_function( new LinearFunction( std::move( coeffs ) ) );
   const double b = 1 + 3 * draw( seed );
   row[ i ].set_lhs( b );
   row[ i ].set_rhs( ( i % 2 ) ? b + 3 : Inf< double >() );
   }
  lp->add_static_constraint( row , "row" );
  owned( lp->get_static_constraint_groups() , & row );

  LinearFunction::v_coeff_pair obj;
  for( int j = 0 ; j < NCols ; ++j )
   obj.emplace_back( & x[ j ] , min ? cost[ j ] : - cost[ j ] );
  auto objective = new FRealObjective(
                             lp , new LinearFunction( std::move( obj ) ) );
  objective->set_sense( min ? Objective::eMin : Objective::eMax , eNoMod );
  lp->set_objective( objective , eNoMod );

  bsc->apply( lp );
  bsc->clear();  // the clear()-ed BlockSolverConfig detaches them at the end
  const auto solvers = lp->get_registered_solvers();
  std::vector< Solver * > s( solvers.begin() , solvers.end() );

  // the data move, the Solver are computed - - - - - - - - - - - - - - - - -
  std::vector< int > done( s.size() , 0 );
  for( int step = 0 ; step <= NSteps ; ++step ) {
   if( step > 0 ) {
    for( int k = 0 ; k < 2 ; ++k ) {
     const int i = int( draw( seed ) * NRows );
     const double b = std::max( 0.2 , row[ i ].get_lhs() +
                                      0.6 * ( draw( seed ) - 0.5 ) );
     if( i % 2 ) {  // the side that does not cross the other goes first
      if( b > row[ i ].get_lhs() ) {
       row[ i ].set_rhs( b + 3 );
       row[ i ].set_lhs( b );
       }
      else {
       row[ i ].set_lhs( b );
       row[ i ].set_rhs( b + 3 );
       }
      }
     else
      row[ i ].set_lhs( b );
     }
    if( step % 7 == 0 ) {
     const int j = int( draw( seed ) * NCols );
     box[ j ].set_rhs( 2 + 8 * draw( seed ) );
     }
    }

   if( s[ 0 ]->compute() != Solver::kOK ) {
    std::cout << sense << " step " << step << ": the reference "
              << s[ 0 ]->classname() << " has not solved the LP" << std::endl;
    ++failures;
    continue;
    }
   const double opt = s[ 0 ]->get_lb();
   const double tol = 1e-6 * std::max( 1.0 , std::abs( opt ) );

   for( std::size_t h = 1 ; h < s.size() ; ++h ) {
    // a cutoff half a unit before the optimum at every other step
    const bool cut = ( step % 2 == 1 );
    s[ h ]->set_par( Solver::dblUpCutOff ,
                     ( cut && min ) ? opt - 0.5 : Inf< double >() );
    s[ h ]->set_par( Solver::dblLwCutOff ,
                     ( cut && ( ! min ) ) ? opt + 0.5 : - Inf< double >() );

    const auto st = s[ h ]->compute();
    ++done[ h ];
    const std::string what = sense + " step " + std::to_string( step ) +
                             ": " + s[ h ]->classname() + " #" +
                             std::to_string( h );
    if( st == Solver::kCutOff ) {
     const double bound = min ? s[ h ]->get_lb() : s[ h ]->get_ub();
     const bool valid = min ? ( bound <= opt + tol ) : ( bound >= opt - tol );
     if( ! cut || ! valid ) {
      std::cout << what << ": kCutOff with bound " << bound << " against "
                << "the optimum " << opt << std::endl;
      ++failures;
      }
     continue;
     }

    if( st != Solver::kOK ) {
     std::cout << what << ": status " << st << std::endl;
     ++failures;
     continue;
     }

    const double lb = s[ h ]->get_lb() , ub = s[ h ]->get_ub();
    if( ( std::abs( lb - opt ) > tol ) || ( std::abs( ub - opt ) > tol ) ) {
     std::cout << what << ": bounds [ " << lb << " , " << ub << " ] against "
               << "the optimum " << opt << std::endl;
     ++failures;
     continue;
     }

    // the solution is feasible and has the optimal value
    s[ h ]->get_var_solution();
    double val = 0 , viol = 0;
    for( int j = 0 ; j < NCols ; ++j ) {
     const double v = x[ j ].get_value();
     val += ( min ? cost[ j ] : - cost[ j ] ) * v;
     viol = std::max( { viol , box[ j ].get_lhs() - v ,
                        v - box[ j ].get_rhs() } );
     }
    for( int i = 0 ; i < NRows ; ++i ) {
     double r = 0;
     for( int j = 0 ; j < NCols ; ++j )
      r += a[ i ][ j ] * x[ j ].get_value();
     viol = std::max( { viol , row[ i ].get_lhs() - r ,
                        r - row[ i ].get_rhs() } );
     }
    if( ( viol > 1e-6 ) || ( std::abs( val - opt ) > tol ) ) {
     std::cout << what << ": solution of value " << val << " with violation "
               << viol << " against the optimum " << opt << std::endl;
     ++failures;
     }
    }
   }

  // the counters- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  for( std::size_t h = 1 ; h < s.size() ; ++h ) {
   auto ms = dynamic_cast< MILPSolver * >( s[ h ] );
   if( ! ms )
    continue;
   const long cert = ms->get_num_certified();
   const long solved = ms->get_num_solved();
   std::cout << sense << " " << s[ h ]->classname() << " #" << h << ": "
             << cert << " answered by the basis, " << solved << " solved"
             << std::endl;
   const auto & name = s[ h ]->classname();
   const bool basis = ( name == "HiGHSMILPSolver" ) ||
                      ( name == "GRBMILPSolver" ) ||
                      ( name == "CPXMILPSolver" );
   if( cert + solved != done[ h ] ) {
    std::cout << sense << " " << s[ h ]->classname() << " #" << h
              << ": counters do not add up to the " << done[ h ]
              << " compute()" << std::endl;
    ++failures;
    }
   if( basis != ( cert > 0 ) ) {
    std::cout << sense << " " << s[ h ]->classname() << " #" << h
              << ( basis ? ": no step answered by the basis"
                         : ": steps answered by a basis it does not keep" )
              << std::endl;
    ++failures;
    }
   }

  bsc->apply( lp );
  delete bsc;
  delete lp;
  }

 std::cout << ( failures ? "KO" : "OK" ) << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_certify_basis.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
