// Quantify the dual 8pi/4pi deviations (set_ell_link_volume etc.) for the UNIFORM
// vs OPTIMIZED geometry at L=LL. Builds lattice -> orbits(cache) -> set_geometry_arm
// -> dual; the [dual dev] lines print to stderr during dual construction.
// Usage: ./chunk_dualdev_claude.o <uniform|optimized>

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
#define LL 64
#endif

#include "sphere.h"
#include "icosahedron.h"
#include "lattices_claude.h"
#include "groups_claude.h"
#include "geometry_arm_claude.h"

constexpr int L = LL;
constexpr Idx N = 10*L*L+2;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif

int main( int argc, char* argv[] ){
  const std::string glabel = (argc>1) ? argv[1] : "uniform";
  const GeomArm geom = (glabel=="uniform") ? GeomArm::Uniform : GeomArm::Optimized;
  std::string xivec = "/projectnb/qfe/misra/IsingS2/data/q5/xivec_"+std::to_string(L)+".dat"; // Rohan
  if( glabel=="optimized_jin" )
    xivec = "/projectnb/qfe/jlin3/IsingS2/Area/Icosahedron/orbit/xivec_"+std::to_string(L)+".dat"; // Jin

  std::cerr << "# ==== dual dev  L=" << L << "  N=" << N << "  arm=" << glabel << " ====" << std::endl;

  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  const std::string cachefile = "cache/orbit_L"+std::to_string(L)+".bin";
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot,
                 std::array<int,2>{0,1}, 0, cachefile );
  set_geometry_arm( lattice, orbits, geom, (geom==GeomArm::Optimized)?xivec:std::string("") );

  RefinedIcosahedronDual dual(lattice);   // strict 1e-12 dual asserts run here
  std::cerr << "# dual OK (8pi/4pi asserts passed at 1e-12).  mean_ell=" << dual.mean_ell << std::endl;
  std::cerr << "# done." << std::endl;
  return 0;
}
