// Same-configs test (L-generic): measure the correlator BOTH ways on IDENTICAL configs.
//  - PRODUCTION: ReducedCorr (source=basePoints x sink=all N) + connected_reduced formula.
//  - DIRECT    : all-to-all SS[x][y], connected with per-vertex <sigma>.
// Same sampler, same configs => any C_red - C_dir difference is pure MEASUREMENT-code, not
// sampling. Dumps (angle, C_red, C_dir, diff). Build (needs HDF5 for correlator_claude.h):
//   see run command in the message (direct compile with HDF5 flags).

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
#include "lattices_claude.h"
#include "groups_claude.h"
#include "connection.h"
#include "fermion.h"
#include "loop.h"
#include "ising.h"
#include "geometry_arm_claude.h"
#include "couplings_claude.h"
#include "ising_tri_claude.h"
#include "correlator_claude.h"

#ifndef LL
#define LL 4
#endif
#ifndef nparallel
#define nparallel 1
#endif
constexpr int L = LL;
constexpr Idx N = 10*L*L + 2;
constexpr Idx N2 = 20*L*L;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif

int main( int argc, char* argv[] ){
  const int Ntherm = (argc>1) ? atoi(argv[1]) : 20000;
  const long Nmeas = (argc>2) ? atol(argv[2]) : 200000;
  const int Nskip  = (argc>3) ? atoi(argv[3]) : 3;
  std::cout << std::scientific << std::setprecision(10);

  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot,
                 std::array<int,2>{0,1}, 0, "" );
  set_geometry_arm( lattice, orbits, GeomArm::Uniform, "" );
  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C(lattice, dual, ising);
  SpinTri<N> sp(lattice, C, CouplingKind::Exact, 999);

  std::vector<Idx> orbit_id(N);
  for(Idx y=0;y<N;y++) orbit_id[y] = orbits.b0_g_pairs[y].first;
  ReducedCorr<N> rc( lattice.basePoints, orbit_id );
  const Idx nb = static_cast<Idx>(lattice.basePoints.size());

  std::vector<double> SS((size_t)N*N,0.0), S1(N,0.0);
  std::vector<int> sc(N);

  for(int i=0;i<Ntherm;i++) sp.heatbath();
  for(long t=0;t<Nmeas;t++){
    for(int k=0;k<Nskip;k++) sp.heatbath();
    rc.meas(sp);                          // PRODUCTION reduced measurement
    for(Idx x=0;x<N;x++) sc[x]=sp.s(x);   // DIRECT all-to-all
    for(Idx x=0;x<N;x++){ S1[x]+=sc[x]; double* r=&SS[(size_t)x*N]; int sx=sc[x]; for(Idx y=0;y<N;y++) r[y]+=sx*sc[y]; }
  }
  const double n = (double)rc.counter;   // = Nmeas

  std::ofstream of("same_configs_L"+std::to_string(L)+"_claude.dat");
  of << std::scientific << std::setprecision(10);
  of << "# angle_deg   C_reduced(prod)   C_direct   diff\n";
  double maxdiff=0.0;
  for(Idx a=0;a<nb;a++){
    const Idx x0 = lattice.basePoints[a];
    const Idx oa = orbit_id[x0];
    const double pa = (double)rc.npts[oa];
    const double S1o_a = (double)rc.sum_s1[oa];
    for(Idx y=0;y<N;y++){
      if(y==x0) continue;
      const Idx oy = orbit_id[y];
      const double py=(double)rc.npts[oy];
      const double S1o_y=(double)rc.sum_s1[oy];
      const double Cred = (double)rc.sum_ss[a*N+y]/n - (S1o_a/(n*pa))*(S1o_y/(n*py));
      const double Cdir = SS[(size_t)x0*N+y]/n - (S1[x0]/n)*(S1[y]/n);
      const V3& vx=lattice.vertices[x0]; const V3& vy=lattice.vertices[y];
      double cth=std::max(-1.0,std::min(1.0, vx.dot(vy)/(vx.norm()*vy.norm())));
      const double ang=std::acos(cth)*180.0/M_PI;
      of << ang << "  " << Cred << "  " << Cdir << "  " << (Cred-Cdir) << "\n";
      maxdiff=std::max(maxdiff,std::abs(Cred-Cdir));
    }
  }
  of.close();
  std::cout << "# max |C_reduced - C_direct| (same configs) = " << maxdiff << std::endl;
  std::cout << "# wrote same_configs_L" << L << "_claude.dat" << std::endl;
  return 0;
}
