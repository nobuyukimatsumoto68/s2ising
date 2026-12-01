// Chunk 3 couplings sandbox: derive the per-simplicial-edge triangular Ising
// couplings for BOTH 2x2 geometry arms (uniform, optimized) and BOTH prescriptions
// (exact via Kramers-Wannier of the hex beta-tilde, affine native-triangle).
// Reports edge count + coupling statistics + the exact-vs-affine discrepancy.
// The couplings are geometry-derived, so they are recomputed per geometry.

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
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
#define LL 2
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

constexpr int L = LL;
constexpr Idx N = 10*L*L+2;
constexpr Idx N2 = 20*L*L;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif


static void report_arm( const char* label,
                        const GeomArm arm,
                        const std::string& xivec_file ){
  // build the chain, injecting the chosen geometry before the dual is built
  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot );
  set_geometry_arm( lattice, orbits, arm, xivec_file );

  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);

  TriangularCouplings<N> C( lattice, dual, ising );

  // link-by-link table: one row per undirected simplicial edge (sequential
  // linkidx, ordered by (iA,iB)), with the exact-affine difference per row.
  // Full table -> .dat (visible in the working dir); short preview -> stdout.
  const std::string fname = "couplings_" + std::string(label) + "_L" + std::to_string(L) + ".dat";
  std::ofstream ofs( fname );
  ofs << std::scientific << std::setprecision(12);
  ofs << "# linkidx iA iB ell ellstar beta_hex L_exact L_affine diff_exact_minus_affine" << std::endl;
  Idx linkidx = 0;
  double dmax = 0.0;
  for(const auto& kv : C.edges){
    const EdgeCoupling& e = kv.second;
    const double diff = e.L_exact - e.L_affine;
    if( std::abs(diff)>dmax ) dmax = std::abs(diff);
    ofs << linkidx << " " << kv.first.first << " " << kv.first.second << " "
        << e.ell << " " << e.ellstar << " " << e.beta_hex << " "
        << e.L_exact << " " << e.L_affine << " " << diff << std::endl;
    linkidx++;
  }
  ofs.close();

  std::cout << "# ---- arm: " << label << " ----  (" << C.nedges()
            << " links, max|diff|=" << dmax << ")  wrote " << fname << std::endl;
  std::cout << "#   linkidx iA iB        L_exact         L_affine         diff" << std::endl;
  linkidx = 0;
  for(const auto& kv : C.edges){
    if( linkidx<8 ){
      const EdgeCoupling& e = kv.second;
      std::cout << "#   " << linkidx << " " << kv.first.first << " " << kv.first.second
                << "   " << e.L_exact << "  " << e.L_affine << "  " << (e.L_exact-e.L_affine) << std::endl;
    }
    linkidx++;
  }
}


int main( int argc, char* argv[] ){
  std::cout << std::scientific << std::setprecision(10);

  std::string xivec_file = "/projectnb/qfe/misra/IsingS2/data/q5/xivec_"+std::to_string(L)+".dat";
  if(argc>=2) xivec_file = argv[1];

  std::cout << "# ==== Chunk 3 couplings (L=" << L << ", N=" << N << ", N2=" << N2 << ") ====" << std::endl;

  report_arm( "uniform",   GeomArm::Uniform,   xivec_file );
  report_arm( "optimized", GeomArm::Optimized, xivec_file );

  std::cout << "# ==== done ====" << std::endl;
  return 0;
}
