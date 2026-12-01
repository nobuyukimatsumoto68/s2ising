// Chunk 5 measurement driver (route b): one (geometry, coupling, stream) run.
// Accumulates the BARE reduced correlators (s-s, eps-eps; source=fundamental
// basePoints x sink=all N) into a resizable HDF5 file, git_tri_2 Obs<T> cadence.
// Auto-resumes from the number of bins already in the .h5 + the paired spin/RNG
// checkpoint. Keep-latest checkpoint policy (removes previous label after the new
// bin+checkpoint are safely written), mirroring git_tri_2 wolff_tri.cc:248.
//
// Usage: ./chunk5_meas_claude.o <seed> <stream> <geom:uniform|optimized>
//                               <coupling:exact|affine>
//                               [binsize=10000] [Nbin=1000] [Ntherm=10000]
//
// Files (this arm): geom_<geom>_L<L>.h5 (shared, written once),
//   corr_<geom>_<coupling>_L<L>_s<stream>.h5 (this stream, resizable),
//   ckpoint_<geom>_<coupling>_L<L>_s<stream>.{lat,rng} (latest only).

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <cstdlib>
#include <cassert>
#include <filesystem>
#include <chrono>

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
#include "groups_claude.h"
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


int main( int argc, char* argv[] ){
  std::cout << std::scientific << std::setprecision(10);

  if(argc<5){
    std::cerr << "usage: " << argv[0]
              << " <seed> <stream> <geom:uniform|optimized> <coupling:exact|affine>"
              << " [binsize=10000] [Nbin=1000] [Ntherm=10000]" << std::endl;
    return 1;
  }
  const int seed        = atoi(argv[1]);
  const int stream      = atoi(argv[2]);
  const std::string glabel = argv[3];
  const std::string clabel = argv[4];
  const int binsize     = (argc>5) ? atoi(argv[5]) : 10000;
  const int Nbin        = (argc>6) ? atoi(argv[6]) : 1000;
  const int Ntherm      = (argc>7) ? atoi(argv[7]) : 10000;

  // int32 storage exactness guard: tightest is eps1 (6 * npts<=120 * binsize).
  assert( 720LL*static_cast<long long>(binsize) < static_cast<long long>(INT32_MAX) );

  // geometry arms: "uniform" (geodesic), "optimized" (Rohan Misra q5 xivec),
  // "optimized_jin" (Jin's q5 xivec). Rohan and Jin are independent q5 optimizations;
  // both ingested via the orbit-triple lookup. NOTE: Rohan's xivec_128 is defective
  // (dual 8pi off by ~0.2%); use optimized_jin for L=128.
  const GeomArm geom = (glabel=="uniform") ? GeomArm::Uniform : GeomArm::Optimized;
  const CouplingKind kind = (clabel=="affine") ? CouplingKind::Affine : CouplingKind::Exact;

  // git_tri_2 sweep cadence
  // Decorrelation: Nheatbath heatbath sweeps + a FIXED (state-independent) Nwolff Wolff
  // updates per block. The old ADAPTIVE rule "Wolff until cumulative flipped >= KFLIP*N"
  // was a detailed-balance BUG (config-dependent #updates biases the ensemble; verified
  // at L=4). Nwolff is set per L, rounded UP from the measured <nwolff> of the (now-
  // invalidated) adaptive runs: L4~6, L16~8, L32~9, L64~10, L96~11, L128~12. Overridable
  // via CHUNK5_NWOLFF.
  const char* nwolff_env = std::getenv("CHUNK5_NWOLFF");
  const char* nheat_env  = std::getenv("CHUNK5_NHEAT");
  const int    Nheatbath = nheat_env ? atoi(nheat_env) : 2;
  const int    Nwolff    = nwolff_env ? atoi(nwolff_env)
                         : (L<=4?6 : L<=16?8 : L<=32?9 : L<=64?10 : L<=96?11 : 12);
  const int    Nrepeat = 1;

  const std::string xivec = (glabel=="optimized_jin")
    ? "/projectnb/qfe/jlin3/IsingS2/Area/Icosahedron/orbit/xivec_"+std::to_string(L)+".dat"   // Jin
    : "/projectnb/qfe/misra/IsingS2/data/q5/xivec_"+std::to_string(L)+".dat";                 // Rohan
  const std::string Ltag  = "L"+std::to_string(L);

  // one self-contained directory per ENSEMBLE = (geometry, coupling, L); the
  // per-stream correlator files and checkpoints live inside it. Optional
  // CHUNK5_ENSROOT env prefixes a parent dir (e.g. "pilot") to keep runs separate.
  const char* ensroot_env = std::getenv("CHUNK5_ENSROOT");
  const std::string ensroot = ensroot_env ? std::string(ensroot_env) : std::string(".");
  const std::string ensdir = ensroot+"/ens_"+glabel+"_"+clabel+"_"+Ltag;
  std::filesystem::create_directories( ensdir );

  const std::string stag      = "s"+std::to_string(stream);
  const std::string geom_file = ensdir+"/geom.h5";
  const std::string corr_file = ensdir+"/corr_"+stag+".h5";
  const std::string ckbase    = ensdir+"/ckpoint_"+stag;

  std::cout << "# ==== Chunk 5 meas: " << ensdir << " / " << stag << "  (N=" << N
            << ", seed=" << seed << ", binsize=" << binsize
            << ", Nbin=" << Nbin << ") ====" << std::endl;

  // ---- build geometry arm ----
  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  // orbit table cached per L (shared across all arms/streams; skips the
  // O(N^2*|I_h|) GetOrbits on subsequent jobs). Cache is uniform-geometry based.
  const std::string cachefile = "cache/orbit_"+Ltag+".bin";
  Orbits orbits( lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot,
                 std::array<int,2>{0,1}, 0, cachefile );
  set_geometry_arm( lattice, orbits, geom, xivec );

  RefinedIcosahedronDual dual(lattice);
  DualSpinStructure spin(dual);
  Fermion D(spin);
  DualLoop<N> loop(D);
  Ising ising(loop);
  TriangularCouplings<N> C( lattice, dual, ising );
  SpinTri<N> sp( lattice, C, kind, seed );

  // geometry file A (per ensemble dir) - write once; needs dual.vols (weights).
  if( !std::filesystem::exists(geom_file) ){
    const std::string xisrc = (geom==GeomArm::Optimized) ? xivec : std::string("");
    write_geometry_h5<N>( geom_file, lattice, orbits, Ih, dual.vols, glabel, xisrc );
    std::cout << "# wrote geometry file " << geom_file << std::endl;
  }

  // per-vertex orbit id (= b0_g_pairs.first) for the orbit-wise one-point
  std::vector<Idx> orbit_id(N);
  for(Idx y=0; y<N; y++) orbit_id[y] = orbits.b0_g_pairs[y].first;

  ReducedCorr<N> rc( lattice.basePoints, orbit_id );
  CorrH5<N> out( corr_file, rc.nb, glabel, clabel, stream, seed,
                 binsize, Nheatbath, Nwolff, Nrepeat, geom_file );

  // ---- resume ----
  const Idx nbin_done = out.nbin();
  const Idx ninit = nbin_done * static_cast<Idx>(binsize);
  if( nbin_done>0 ){
    sp.read( ckbase+"_b"+std::to_string(nbin_done) );
    std::cout << "# resume: " << nbin_done << " bins on disk, restored "
              << ckbase << "_b" << nbin_done << " (ninit=" << ninit << ")" << std::endl;
  } else {
    // fresh .h5: optionally SEED the spin config from an external (already
    // thermalized) checkpoint - e.g. resume the binsize=1e5 production from the
    // pilot's b10 config - else thermalize from cold.
    const char* seed_ckpt = std::getenv("CHUNK5_SEED_CKPT");
    if( seed_ckpt && std::filesystem::exists( std::string(seed_ckpt)+".lat" ) ){
      sp.read( seed_ckpt );
      std::cout << "# fresh .h5; seeded config from " << seed_ckpt
                << " (assumed thermalized; skip thermalization)" << std::endl;
    } else {
      long dump = 0;
      for(int i=0; i<Ntherm; i++) sp.update_block( Nheatbath, Nwolff, dump );
      std::cout << "# fresh: thermalized " << Ntherm << " blocks (Nheat=" << Nheatbath
                << ", Nwolff=" << Nwolff << " fixed)" << std::endl;
    }
  }

  // graceful wall-clock stop: leave the SGE allocation cleanly (checkpointed)
  // before the h_rt kill, so a chained resubmit continues instead of wasting a
  // half-done bin. CHUNK5_MAXSEC seconds (default 11.5h; <=0 disables).
  const char* maxsec_env = std::getenv("CHUNK5_MAXSEC");
  const double max_seconds = maxsec_env ? atof(maxsec_env) : 41400.0;
  const auto t_start = std::chrono::steady_clock::now();
  bool time_stop = false;

  // ---- run ----
  const Idx Nconf = static_cast<Idx>(Nbin) * static_cast<Idx>(binsize);
  long bin_cluster = 0;   // total flipped over all Wolff in the current bin
  long bin_nwolff  = 0;   // total Wolff updates in the current bin
  for(Idx n=ninit; n<Nconf; n++){

    bin_nwolff += sp.update_block( Nheatbath, Nwolff, bin_cluster );

    rc.meas( sp );

    if( (n+1)%binsize==0 ){
      const Idx label = (n+1)/binsize;
      // per-bin scalar observables: mean Wolff cluster size (~chi) and mean #Wolff
      // per measurement (~L^{1/4}).
      const double mean_cluster = static_cast<double>(bin_cluster)/static_cast<double>(bin_nwolff);
      const double mean_nwolff  = static_cast<double>(bin_nwolff)/static_cast<double>(binsize);

      // order = checkpoint -> append h5 bin -> remove previous label, so the .h5
      // bin count and the surviving checkpoint stay consistent across a crash.
      // store the RAW sums (cluster_sum, nwolff); analysis divides.
      sp.ckpoint( ckbase+"_b"+std::to_string(label) );
      rc.write_and_clear( out, static_cast<int64_t>(bin_cluster), static_cast<int64_t>(bin_nwolff) );

      // keep-latest (git_tri_2 wolff_tri.cc:248, user-directed; removes only this
      // stream's own previous checkpoint, never any data/geometry file).
      const Idx prev = label-1;
      if( prev>=1 ){
        std::error_code ec;
        std::filesystem::remove( ckbase+"_b"+std::to_string(prev)+".lat", ec );
        std::filesystem::remove( ckbase+"_b"+std::to_string(prev)+".rng", ec );
      }

      const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - t_start;
      std::cout << "# bin " << label << "/" << Nbin
                << "  <|m|>=" << std::fabs(sp.m()) << "  <E>=" << sp.energy()
                << "  <clus>=" << mean_cluster << "  <nw>=" << mean_nwolff
                << "  elapsed=" << elapsed.count() << "s" << std::endl;
      bin_cluster = 0;
      bin_nwolff  = 0;

      if( max_seconds>0.0 && elapsed.count()>max_seconds && label<Nbin ){
        time_stop = true;
        std::cout << "# time limit " << max_seconds << "s reached after bin " << label
                  << "/" << Nbin << "; checkpointed, exiting for chained resubmit." << std::endl;
        break;
      }
    }
  }

  const Idx done = out.nbin();
  if( time_stop || done<static_cast<Idx>(Nbin) ){
    std::cout << "# INCOMPLETE: " << done << "/" << Nbin << " bins done; resubmit to continue." << std::endl;
    return 2;
  }
  std::cout << "# ==== done (" << done << " bins total) ====" << std::endl;
  return 0;
}
