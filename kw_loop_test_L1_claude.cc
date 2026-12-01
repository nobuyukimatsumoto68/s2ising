// KW cross-check at L=1: the DEBUGGED dual loop expansion vs the TRIANGULAR (simplicial)
// Ising with our exact coupling (the model chunk5 actually simulates).
//
// A loop config q is a PRIMAL spin configuration: loop.set(q) traces its domain walls on
// the dual lattice. For the SAME q the two representations must give the same loop weight:
//   dual   (debugged):  ising.eval_loop(q) = prod_{domain-wall dual edges} tanh(beta_hex)
//   triang (ours)     :  prod_{broken primal edges} exp(-2 L_exact)
// and by our coupling definition L_exact = -(1/2) log tanh(beta_hex)  =>  exp(-2 L_exact) =
// tanh(beta_hex). So they match iff our L_exact AND the primal-edge<->dual-link geometry
// (TriangularCouplings) are consistent with the loop expansion (linkSimp2Dual).
//
// STAGE 1: loop-by-loop for SMALL loops (Hamming weight 1,2).  STAGE 2: full 2^N sum + Z_tri.
// Match to machine precision => exact coupling + triangular geometry are correct.

#include <iostream>
#include <iomanip>
#include <vector>
#include <array>
#include <cmath>
#include <fstream>
#include <bitset>

#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>

#include <cstdint>
using Idx = std::int_fast64_t;
using V3 = Eigen::Vector3d;
using V2 = Eigen::Vector2d;
using M3 = Eigen::Matrix3d;
using M2 = Eigen::Matrix2cd;
using Complex = std::complex<double>;

#include "sphere.h"
#include "icosahedron.h"
#include "lattices.h"
#include "groups.h"
#include "connection.h"
#include "fermion.h"
#include "loop.h"
#include "ising.h"
#include "couplings_claude.h"

constexpr int L = 1;
constexpr Idx N = 10*L*L + 2;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif

static int popcount_idx( Idx q ){
  int c = 0;
  while( q ){ c += (int)(q & 1); q >>= 1; }
  return c;
}

int main(){
  std::cout << std::scientific << std::setprecision(16);

  RefinedIcosahedron lattice(L);
  assert( lattice.NVertices()==N );
  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C(lattice, dual, ising);

  // unique primal edges + L_exact (the couplings chunk5 uses)
  std::vector<std::array<Idx,2>> ei;
  std::vector<double> eL;
  double sumL = 0.0;
  for(const auto& kv : C.edges){
    ei.push_back( { kv.first.first, kv.first.second } );
    eL.push_back( kv.second.L_exact );
    sumL += kv.second.L_exact;
  }
  const int NE = (int)ei.size();
  std::cout << "# L=" << L << " N=" << N << " nedges=" << NE
            << " sumL=" << sumL << std::endl;

  // triangular domain-wall weight of config q: prod_{broken primal edges} exp(-2 L_exact)
  auto tri_w = [&]( Idx q )->double{
    double w = 1.0;
    for(int e=0;e<NE;e++){
      const int bi = (int)( (q >> ei[e][0]) & 1 );
      const int bj = (int)( (q >> ei[e][1]) & 1 );
      if( bi != bj ) w *= std::exp( -2.0*eL[e] );
    }
    return w;
  };

  // ---- STAGE 1: loop-by-loop for small loops ----
  std::cout << "\n=== STAGE 1: loop-by-loop (Hamming weight 1,2) ===" << std::endl;
  std::cout << std::setprecision(12);
  std::cout << "     q  wt        dual=eval_loop          triang=prod e^-2L        ratio" << std::endl;
  for(Idx q=0; q<(Idx(1)<<N); q++){
    const int w = popcount_idx(q);
    if( w!=1 && w!=2 ) continue;
    const double dw = ising.eval_loop(q);
    const double tw = tri_w(q);
    std::cout << "  " << std::setw(4) << q << "  " << w << "   "
              << std::setw(22) << dw << "   " << std::setw(22) << tw
              << "   " << (dw!=0.0 ? tw/dw : 0.0) << std::endl;
  }

  // ---- STAGE 2: full sum over 2^N + partition function ----
  std::cout << "\n=== STAGE 2: full 2^" << N << " sum ===" << std::endl;
  std::cout << std::setprecision(16);
  double loopsum = 0.0, triwsum = 0.0, maxreldiff = 0.0;
  for(Idx q=0; q<(Idx(1)<<N); q++){
    const double dw = ising.eval_loop(q);
    const double tw = tri_w(q);
    loopsum += dw;
    triwsum += tw;
    const double rd = std::abs(tw-dw)/(std::abs(dw)+1e-300);
    if( rd > maxreldiff ) maxreldiff = rd;
  }
  const double Ztri_direct = std::exp(sumL) * triwsum;   // = sum_q exp(sum_edges L s_i s_j)
  const double Ztri_loop   = std::exp(sumL) * loopsum;   // via the debugged loop expansion
  std::cout << "  Sum_q dual (loop sum)             = " << loopsum << std::endl;
  std::cout << "  Sum_q triang (domain-wall weight) = " << triwsum << std::endl;
  std::cout << "  max loop-by-loop rel diff         = " << maxreldiff << std::endl;
  std::cout << "  Z_tri (direct)                    = " << Ztri_direct << std::endl;
  std::cout << "  Z_tri (via dual loop expansion)   = " << Ztri_loop << std::endl;
  std::cout << "  Z_tri ratio (direct/loopexp)      = "
            << (loopsum!=0.0 ? triwsum/loopsum : 0.0) << std::endl;
  std::cout << "\n  PASS if max rel diff ~ 1e-14 and ratio = 1." << std::endl;
  return 0;
}
