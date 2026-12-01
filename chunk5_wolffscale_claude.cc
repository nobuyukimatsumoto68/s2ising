// Scaling check for the ADAPTIVE decorrelation (SpinTri::update_block): measure
// the mean Wolff cluster size <|C|> (~chi ~ L^{7/4}, fraction ~L^{-1/4} of N) and
// the mean #Wolff per block needed to flip KFLIP*N spins (~L^{1/4}). No correlator
// measurement -> fast at all L. Uniform geometry, exact coupling (universality;
// arm-independent). Orbit table loaded from cache for quick startup.
//
// Usage: ./chunk5_wolffscale_claude.o [KFLIP=2.0] [Nheat=2] [Ntherm=300] [Nmeas=1000]

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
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
#define LL 32
#endif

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

constexpr int L = LL;
constexpr Idx N = 10*L*L+2;
constexpr Idx N2 = 20*L*L;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif

int main( int argc, char* argv[] ){
  std::cout << std::scientific << std::setprecision(6);

  const double KFLIP = (argc>1) ? atof(argv[1]) : 2.0;
  const int Nheat    = (argc>2) ? atoi(argv[2]) : 2;
  const int Ntherm   = (argc>3) ? atoi(argv[3]) : 300;
  const int Nmeas    = (argc>4) ? atoi(argv[4]) : 1000;

  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  const std::string cachefile = "cache/orbit_L"+std::to_string(L)+".bin";
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot,
                 std::array<int,2>{0,1}, 0, cachefile );
  set_geometry_arm( lattice, orbits, GeomArm::Uniform, "" );

  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C( lattice, dual, ising );
  SpinTri<N> sp( lattice, C, CouplingKind::Exact, 1 );

  long dump = 0;
  for(int i=0; i<Ntherm; i++) sp.update_block( Nheat, KFLIP, dump );

  long tot_cluster = 0;
  long tot_nwolff  = 0;
  for(int i=0; i<Nmeas; i++) tot_nwolff += sp.update_block( Nheat, KFLIP, tot_cluster );

  const double mean_cluster = static_cast<double>(tot_cluster)/static_cast<double>(tot_nwolff);
  const double mean_nwolff  = static_cast<double>(tot_nwolff)/static_cast<double>(Nmeas);

  std::cout << "SCALE  L= " << L << "  N= " << N
            << "  <cluster>= " << mean_cluster
            << "  <cluster>/N= " << mean_cluster/static_cast<double>(N)
            << "  <nwolff>= " << mean_nwolff
            << "  (KFLIP=" << KFLIP << ")" << std::endl;
  return 0;
}
