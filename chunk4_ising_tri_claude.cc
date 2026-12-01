// Chunk 4 triangular Ising sampler test: run all four 2x2 arms
// (uniform/optimized geometry x exact/affine coupling), thermalize, and measure.
// For inspection, EVERY measured config is saved:
//   configs_<geom>_<coupling>_L<L>.dat : one line per config = 0/1 over N vertices
//   obs_<geom>_<coupling>_L<L>.dat      : one row per config = "mag energy"
//   vertices_<geom>_L<L>.dat            : N rows "x y z" (once per geometry)

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <cstdlib>
#include <memory>

#include <omp.h>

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
#define nparallel 1
#endif

#ifndef LL
#define LL 4
#endif

#include "sphere.h"
#include "icosahedron.h"
#include "lattices_claude.h"
#include "groups.h"
#include "connection.h"
#include "fermion.h"
#include "loop.h"
#include "ising.h"
#include "geometry_arm_claude.h"
#include "couplings_claude.h"
#include "ising_tri_claude.h"

constexpr int L = LL;
constexpr Idx N = 10*L*L+2;
constexpr Idx N2 = 20*L*L;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif


static void run_arm( const std::string& glabel,
                     const std::string& clabel,
                     RefinedIcosahedron& lattice,
                     TriangularCouplings<N>& C,
                     const CouplingKind kind,
                     const int seed,
                     const int Ntherm,
                     const int Nmeas ){
  SpinTri<N> sp( lattice, C, kind, seed );

  // neighbor sanity: 12 valence-5 sites, rest valence-6
  int n5=0, n6=0, nother=0;
  for(Idx v=0; v<N; v++){
    const size_t d = sp.nbr[v].size();
    if(d==5) n5++;
    else if(d==6) n6++;
    else nother++;
  }

  // thermalize
  for(int i=0; i<Ntherm; i++){
    sp.heatbath();
    sp.wolff();
  }

  // measure + save every config
  const std::string tag = glabel+"_"+clabel+"_L"+std::to_string(L);
  std::ofstream cfg( "configs_"+tag+".dat" );
  std::ofstream obs( "obs_"+tag+".dat" );
  obs << std::scientific << std::setprecision(12);

  double sm=0.0, sm2=0.0, sm4=0.0, sm6=0.0, sm8=0.0, sm10=0.0, sm12=0.0, se=0.0;
  for(int i=0; i<Nmeas; i++){
    sp.heatbath();
    sp.wolff();
    const double mm = sp.m();
    const double am = std::abs(mm);
    const double a2 = am*am;
    const double en = sp.energy();
    sm += am;
    sm2 += a2;
    sm4 += a2*a2;
    sm6 += a2*a2*a2;
    sm8 += a2*a2*a2*a2;
    sm10 += a2*a2*a2*a2*a2;
    sm12 += a2*a2*a2*a2*a2*a2;
    se += en;
    cfg << sp.s.print() << "\n";
    obs << mm << " " << en << "\n";
  }
  cfg.close();
  obs.close();

  const double n = static_cast<double>(Nmeas);
  const double M2 = sm2/n;
  const double M4 = sm4/n;
  const double binder = 1.0 - M4/(3.0*M2*M2);

  std::cout << "# " << glabel << " / " << clabel
            << "  nbr(5/6/other)=" << n5 << "/" << n6 << "/" << nother << std::endl;
  std::cout << "#   <|m|>=" << sm/n << "  m2=" << M2 << "  m4=" << M4
            << "  m6=" << sm6/n << "  m8=" << sm8/n
            << "  m10=" << sm10/n << "  m12=" << sm12/n << std::endl;
  std::cout << "#   <E>=" << se/n << "  Binder U=" << binder
            << "  (saved " << Nmeas << " configs -> configs_" << tag << ".dat)" << std::endl;
}


static void build_geom_and_run( const GeomArm geom,
                                const std::string& glabel,
                                const std::string& xivec,
                                const int seed,
                                const int Ntherm,
                                const int Nmeas ){
  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot );
  set_geometry_arm( lattice, orbits, geom, xivec );

  // save vertex positions once per geometry
  {
    std::ofstream vf( "vertices_"+glabel+"_L"+std::to_string(L)+".dat" );
    vf << std::scientific << std::setprecision(16);
    for(Idx v=0; v<N; v++) vf << lattice.vertices[v].transpose() << "\n";
  }

  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C( lattice, dual, ising );

  run_arm( glabel, "exact",  lattice, C, CouplingKind::Exact,  seed, Ntherm, Nmeas );
  run_arm( glabel, "affine", lattice, C, CouplingKind::Affine, seed, Ntherm, Nmeas );
}


int main( int argc, char* argv[] ){
  std::cout << std::scientific << std::setprecision(10);

  int seed = 1;
  if(argc>=2) seed = atoi(argv[1]);
  const std::string xivec = "/projectnb/qfe/misra/IsingS2/data/q5/xivec_"+std::to_string(L)+".dat";

  const int Ntherm = 10000;
  const int Nmeas  = 50000;
  std::cout << "# ==== Chunk 4 triangular Ising (L=" << L << ", N=" << N
            << ", Ntherm=" << Ntherm << ", Nmeas=" << Nmeas << ", seed=" << seed << ") ====" << std::endl;

  build_geom_and_run( GeomArm::Uniform,   "uniform",   xivec, seed, Ntherm, Nmeas );
  build_geom_and_run( GeomArm::Optimized, "optimized", xivec, seed, Ntherm, Nmeas );

  std::cout << "# ==== done ====" << std::endl;
  return 0;
}
