// Diagnostic: why does PRIMAL Orbits crash (GetFundPts assert) at L>=16?
// Builds the primal Orbits in diag mode (no assert) and reports:
//   diag_max_match  : worst nearest-vertex distance over all (ix,ig) group images
//   diag_n_unmatched: # images whose nearest vertex is >= 1e-12 (matching failure)
//   diag_n_uncovered: # vertices whose orbit contains NO basePoint (coverage failure)
//   nbase vs #distinct-orbits : is the primal basePoints a complete set of reps?
// Geometry+groups only; no connection/fermion chain.

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <set>
#include <cmath>
#include <cstdlib>

#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>

#include <cstdint>
using Idx = std::int_fast64_t;
using V3 = Eigen::Vector3d;
using V2 = Eigen::Vector2d;
using M3 = Eigen::Matrix3d;
using M2 = Eigen::Matrix2cd;
using Complex = std::complex<double>;

#ifndef nparallel
#define nparallel 8
#endif

#ifndef LL
#define LL 16
#endif

#include "sphere.h"
#include "icosahedron.h"
#include "lattices_claude.h"
#include "groups_claude.h"

constexpr int L = LL;
constexpr Idx N = 10*L*L+2;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif

int main(){
  std::cout << std::scientific << std::setprecision(6);
  std::cout << "# ==== primal Orbits diag  L=" << L << "  N=" << N << " ====" << std::endl;

  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;

  // PRIMAL orbits (validator for the GetBasePoints wedge fix)
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes,
                 lattice, Ih, rot );

  // count distinct orbits = # distinct min-index reps over the orbit table
  std::set<Idx> reps;
  for(Idx ix=0; ix<N; ix++){
    Idx r = ix;
    for(int ig=0; ig<NIh; ig++) r = std::min( r, orbits.orbits[ix][ig] );
    reps.insert(r);
  }

  // coverage: every orbit must contain a basePoint (else GetFundPts would assert)
  std::set<Idx> bp( lattice.basePoints.begin(), lattice.basePoints.end() );
  Idx n_uncovered = 0;
  std::set<Idx> seen;
  for(Idx ix=0; ix<N; ix++){
    Idx r = ix;
    for(int ig=0; ig<NIh; ig++) r = std::min( r, orbits.orbits[ix][ig] );
    if( seen.count(r) ) continue;
    seen.insert(r);
    bool covered = false;
    for(int ig=0; ig<NIh; ig++) if( bp.count(orbits.orbits[ix][ig]) ){ covered=true; break; }
    if(!covered) n_uncovered++;
  }

  std::cout << "#   primal basePoints.size() = " << lattice.basePoints.size()
            << "   #distinct-orbits = " << reps.size()
            << "   uncovered-orbits = " << n_uncovered << std::endl;
  if( static_cast<Idx>(lattice.basePoints.size())==static_cast<Idx>(reps.size()) && n_uncovered==0 )
    std::cout << "#   VERDICT: OK (basePoints == #orbits, all covered)." << std::endl;
  else
    std::cout << "#   VERDICT: basePoints INCOMPLETE (GetBasePoints enumeration bug)." << std::endl;

  return 0;
}
