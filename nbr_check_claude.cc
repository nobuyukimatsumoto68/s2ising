// Does the SpinTri sampler's neighbor graph (nbr[], built via lattice.shift, poles skipped)
// match the VALIDATED coupling graph C.edges (which passed the L=1,2 loop test)? A mismatch
// = the MC simulates the wrong graph => wrong correlator, independent of heatbath/Wolff.
// L-generic (LL). Build:  LVALS="4" bash tmp_claude.sh nbr_check_claude

#include <iostream>
#include <iomanip>
#include <vector>
#include <array>
#include <set>
#include <map>
#include <cmath>
#include <fstream>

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
#include "ising_tri_claude.h"

#ifndef LL
#define LL 4
#endif
constexpr int L = LL;
constexpr Idx N = 10*L*L + 2;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif

int main(){
  std::cout << std::setprecision(10);
  RefinedIcosahedron lattice(L);
  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C(lattice, dual, ising);
  SpinTri<N> sp(lattice, C, CouplingKind::Exact, 1);

  // edge set from the VALIDATED couplings
  std::set<std::pair<Idx,Idx>> Ec;
  for(const auto& kv : C.edges) Ec.insert(kv.first);

  // edge set from the SAMPLER's neighbor lists
  std::set<std::pair<Idx,Idx>> En;
  for(Idx v=0; v<N; v++)
    for(const Idx w : sp.nbr[v])
      En.insert( { std::min(v,w), std::max(v,w) } );

  std::cout << "# L=" << L << " N=" << N
            << "  |C.edges|=" << Ec.size() << "  |nbr edges|=" << En.size() << std::endl;

  // discrepancies
  int miss=0, extra=0;
  for(const auto& e : Ec) if(!En.count(e)){ if(miss<20) std::cout << "  MISSING from nbr: (" << e.first << "," << e.second << ")\n"; miss++; }
  for(const auto& e : En) if(!Ec.count(e)){ if(extra<20) std::cout << "  EXTRA in nbr   : (" << e.first << "," << e.second << ")\n"; extra++; }
  std::cout << "  edges in C.edges missing from nbr = " << miss << std::endl;
  std::cout << "  edges in nbr not in C.edges       = " << extra << std::endl;

  // valence histograms
  std::map<int,int> hnbr, hc;
  for(Idx v=0; v<N; v++) hnbr[(int)sp.nbr[v].size()]++;
  std::vector<int> valc(N,0);
  for(const auto& e : Ec){ valc[e.first]++; valc[e.second]++; }
  for(Idx v=0; v<N; v++) hc[valc[v]]++;
  std::cout << "  valence histogram (nbr)     :";
  for(auto& kv : hnbr) std::cout << " " << kv.first << "->" << kv.second;
  std::cout << std::endl;
  std::cout << "  valence histogram (C.edges) :";
  for(auto& kv : hc) std::cout << " " << kv.first << "->" << kv.second;
  std::cout << std::endl;

  // the poles specifically (idxN/idxS are skipped in the nbr outer loop)
  const Idx iN = lattice.idxN(), iS = lattice.idxS();
  std::cout << "  pole N idx=" << iN << " : nbr-valence=" << sp.nbr[iN].size()
            << "  C-valence=" << valc[iN] << "   nbr={";
  for(const Idx w : sp.nbr[iN]) std::cout << w << " ";
  std::cout << "}" << std::endl;
  std::cout << "  pole S idx=" << iS << " : nbr-valence=" << sp.nbr[iS].size()
            << "  C-valence=" << valc[iS] << "   nbr={";
  for(const Idx w : sp.nbr[iS]) std::cout << w << " ";
  std::cout << "}" << std::endl;

  std::cout << "\n  RESULT: " << ((miss==0 && extra==0) ? "nbr == C.edges (sampler graph OK)"
                                                        : "MISMATCH -> sampler simulates the wrong graph (BUG)")
            << std::endl;
  return 0;
}
