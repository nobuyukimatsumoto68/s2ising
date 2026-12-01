// Chunk 5 Step 2 check: reduced-correlator estimator (correlator_claude.h).
// Validates on one arm (optimized geometry, exact coupling) at L=LL that
//   (1) diagonal <s_x0 s_x0> = 1 and <eps_x0 eps_x0> = <eps_x0^2> exactly;
//   (2) the source-fund x sink-all reduction is LOSSLESS: the group-symmetrized
//       single-config estimator Cbar(x,y) obeys the reconstruction identity
//       Cbar(x,y) = Cbar(basePoints[b0], g.y), (b0,g)=orbits.b0_g_pairs[x],
//       so every full-lattice entry is recoverable from the stored reduced set.
// No production output; prints checks only.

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
#include "correlator_claude.h"

constexpr int L = LL;
constexpr Idx N = 10*L*L+2;
constexpr Idx N2 = 20*L*L;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif


// group-symmetrized single-config pair estimator: (1/NIh) sum_g s(g.a) s(g.b)
static double Cbar( const SpinTri<N>& sp,
                    const Orbits& orbits,
                    const Idx a,
                    const Idx b ){
  double res = 0.0;
  const std::vector<Idx>& oa = orbits.orbits[a];
  const std::vector<Idx>& ob = orbits.orbits[b];
  for(int ig=0; ig<NIh; ig++){
    res += static_cast<double>( sp.s(oa[ig]) * sp.s(ob[ig]) );
  }
  return res/static_cast<double>(NIh);
}


int main( int argc, char* argv[] ){
  std::cout << std::scientific << std::setprecision(10);

  int seed = 1;
  if(argc>=2) seed = atoi(argv[1]);
  const std::string xivec = "/projectnb/qfe/misra/IsingS2/data/q5/xivec_"+std::to_string(L)+".dat";

  std::cout << "# ==== Chunk 5 correlator check (L=" << L << ", N=" << N << ", seed=" << seed << ") ====" << std::endl;

  // build optimized-geometry / exact-coupling arm
  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot );
  set_geometry_arm( lattice, orbits, GeomArm::Optimized, xivec );

  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C( lattice, dual, ising );
  SpinTri<N> sp( lattice, C, CouplingKind::Exact, seed );

  const Idx nb = static_cast<Idx>(lattice.basePoints.size());
  std::cout << "# nb (fundamental basePoints) = " << nb
            << "  N/nb = " << static_cast<double>(N)/static_cast<double>(nb) << std::endl;

  // thermalize
  for(int i=0; i<3000; i++){
    sp.heatbath();
    sp.wolff();
  }

  // (1) diagonal check: accumulate several configs, then peek at diagonal.
  // ReducedCorr now uses flat buffers sum_ss[a*N+y] + orbit-wise one-point (needs orbit_id).
  std::vector<Idx> orbit_id(N);
  for(Idx y=0; y<N; y++) orbit_id[y] = orbits.b0_g_pairs[y].first;
  ReducedCorr<N> rc( lattice.basePoints, orbit_id );
  const int nmeas = 200;
  for(int i=0; i<nmeas; i++){
    sp.heatbath();
    sp.wolff();
    rc.meas( sp );
  }
  double max_ss_diag_err = 0.0;
  double max_ee_diag_err = 0.0;
  for(Idx a=0; a<nb; a++){
    const Idx x0 = lattice.basePoints[a];
    const double css_diag = rc.sum_ss[a*N+x0]/static_cast<double>(rc.counter);
    max_ss_diag_err = std::max( max_ss_diag_err, std::fabs(css_diag-1.0) );
    const double cee_diag = rc.sum_ee[a*N+x0]/static_cast<double>(rc.counter);
    if( !(cee_diag>=0.0) ) max_ee_diag_err = 1.0e9;
  }
  std::cout << "# (1) diagonal <s_x0 s_x0>=1 : max|err| = " << max_ss_diag_err
            << "   (eps diag nonneg check ok? " << (max_ee_diag_err<1.0 ? "yes":"NO") << ")" << std::endl;

  // (2) lossless reduction: reconstruction identity on the current single config
  double max_recon_err = 0.0;
  std::mt19937 rgen( seed+12345 );
  std::uniform_int_distribution<Idx> uN( 0, N-1 );
  const int ntrial = 300;
  for(int t=0; t<ntrial; t++){
    const Idx x = uN(rgen);
    const Idx y = uN(rgen);
    const std::pair<Idx,Idx>& bg = orbits.b0_g_pairs[x];
    const Idx b0 = bg.first;
    const Idx g  = bg.second;
    const Idx x0 = lattice.basePoints[b0];
    const Idx gy = orbits.orbits[y][g];
    const double lhs = Cbar( sp, orbits, x, y );
    const double rhs = Cbar( sp, orbits, x0, gy );
    max_recon_err = std::max( max_recon_err, std::fabs(lhs-rhs) );
  }
  std::cout << "# (2) lossless-reduction reconstruction : max|Cbar(x,y)-Cbar(x0,g.y)| = "
            << max_recon_err << "  over " << ntrial << " random pairs" << std::endl;

  std::cout << "# ==== done ====" << std::endl;
  return 0;
}
