// Heatbath-ONLY correlator test (no Wolff), L-generic (LL). Measures the simplicial
// spin two-point <sigma_x sigma_y> and one-point <sigma_x>, dumps (geodesic angle, corr)
// per pair for an exponent fit against the analytic [sin(theta/2)]^{-1/4}. Poles ARE
// updated (heatbath loops all N). Build:  LVALS="4" bash tmp_claude.sh heatbath_corr_claude

#include <iostream>
#include <iomanip>
#include <vector>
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

int main( int argc, char* argv[] ){
  const int Ntherm = (argc>1) ? atoi(argv[1]) : 20000;
  const long Nmeas = (argc>2) ? atol(argv[2]) : 200000;
  const int Nskip  = (argc>3) ? atoi(argv[3]) : 3;
  const int mode   = (argc>4) ? atoi(argv[4]) : 0;   // 0=heatbath-only, 1=Wolff-only
  std::cout << std::scientific << std::setprecision(10);

  RefinedIcosahedron lattice(L);
  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C(lattice, dual, ising);
  SpinTri<N> sp(lattice, C, CouplingKind::Exact, 12345);

  const char* mname = (mode==0)?"heatbath":(mode==1)?"Wolff":"update_block";
  std::cout << "# " << mname << "  L=" << L << " N=" << N
            << "  Ntherm=" << Ntherm << " Nmeas=" << Nmeas << " Nskip=" << Nskip << std::endl;

  long dump=0;
  for(int i=0;i<Ntherm;i++){ if(mode==0) sp.heatbath(); else if(mode==1) sp.wolff(); else if(mode==2) sp.update_block(2,6,dump); else { sp.heatbath(); sp.heatbath(); for(int w=0;w<5;w++) sp.wolff(); } }

  std::vector<double> SS((size_t)N*N, 0.0);           // <sigma_x sigma_y> accumulator
  std::vector<double> S1(N, 0.0);
  std::vector<int> sc(N);
  for(long t=0; t<Nmeas; t++){
    for(int k=0;k<Nskip;k++){ if(mode==0) sp.heatbath(); else if(mode==1) sp.wolff(); else if(mode==2) sp.update_block(2,6,dump); else { sp.heatbath(); sp.heatbath(); for(int w=0;w<5;w++) sp.wolff(); } }
    for(Idx x=0;x<N;x++) sc[x] = sp.s(x);
    for(Idx x=0;x<N;x++){
      S1[x] += sc[x];
      double* r = &SS[(size_t)x*N];
      const int sx = sc[x];
      for(Idx y=0;y<N;y++) r[y] += sx*sc[y];
    }
  }
  const double inv = 1.0/static_cast<double>(Nmeas);

  double maxs1 = 0.0;
  for(Idx x=0;x<N;x++) maxs1 = std::max(maxs1, std::abs(S1[x]*inv));
  std::cout << "# max |<sigma_x>| = " << maxs1 << "  (should be ~0: no vev)" << std::endl;

  // nearest-neighbor correlator (a clean short-distance anchor)
  double nn=0.0; long nnc=0;
  for(Idx x=0;x<N;x++) for(const Idx y: sp.nbr[x]) if(y>x){ nn += SS[(size_t)x*N+y]*inv; nnc++; }
  std::cout << "# <sigma_x sigma_nn> (mean over edges) = " << nn/nnc << std::endl;

  // dump (angle_deg, <ss>) for all pairs x<y
  const std::string tag = (mode==0)?"hb":(mode==1)?"wolff":"ublock";
  std::ofstream of("heatbath_corr_L"+std::to_string(L)+"_"+tag+"_claude.dat");
  of << std::scientific << std::setprecision(10);
  of << "# angle_deg   <sigma_x sigma_y>\n";
  for(Idx x=0;x<N;x++){
    const V3& vx = lattice.vertices[x];
    for(Idx y=x+1;y<N;y++){
      const V3& vy = lattice.vertices[y];
      double c = vx.dot(vy)/(vx.norm()*vy.norm());
      c = std::max(-1.0, std::min(1.0, c));
      const double ang = std::acos(c)*180.0/M_PI;
      of << ang << "  " << SS[(size_t)x*N+y]*inv << "\n";
    }
  }
  of.close();
  std::cout << "# wrote heatbath_corr_L" << L << "_" << tag << "_claude.dat" << std::endl;
  return 0;
}
