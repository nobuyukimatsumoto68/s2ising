#pragma once

#include <highfive/highfive.hpp>

#include <vector>
#include <string>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>

// Chunk 5 (route b) reduced-correlator accumulator + HDF5 writer for the s-s and
// eps-eps Y_lm degeneracy test. Stores the BARE (NOT orbit-Z-renormalized)
// chunk-averaged correlators; source leg = fundamental-domain basePoints (nb reps),
// sink leg = ALL N vertices. This source-fund x sink-all reduction is the MAXIMAL
// lossless icosahedral reduction (C(g x0, g y)=C(x0, y); sink NOT foldable alone).
// Layout + rationale: s2ising_h5_format_claude.md, [[two-by-two-design]].
//
// Binning mimics git_tri_2 Obs<T>: accumulate per measured config, then every
// binsize configs append a bin-AVERAGE slab to the resizable HDF5 datasets and
// clear. One bin = one chunk = one jackknife datum. cadence = git_tri_2
// (Nrepeat=4 x (Nheatbath=4 + Nwolff=10)), binsize=1e4. NO gzip.
//
// eps operator: SpinTri::eps(x) = sum_{y~x} s_x s_y (vertex, unweighted).
// ONE-POINT IS ORBIT-WISE (size nb): <s_y>, <eps_y> depend only on the orbit of y,
// so store one orbit-AVERAGED value per orbit (index a <-> basePoints[a]). Analysis
// forms the connected eps-eps via <eps_y> = eps1[orbit_id(y)].
//
// HDF5 via HighFive (opt/highfive) over static HDF5 2.2.0; link -lhdf5 -ldl -lz -lm.


// ----- geometry file A: written ONCE per (geometry arm, L); analysis is
//       self-contained from it (Ylm from vertices; orbit id / Z / full-C
//       reconstruction from antipodal + orbits + b0_g_pairs). -----
template<Idx N>
inline void write_geometry_h5( const std::string& fname,
                               RefinedIcosahedron& lattice,
                               Orbits& orbits,
                               FullIcosahedralGroup& Ih,
                               const std::vector<double>& weights,
                               const std::string& geom,
                               const std::string& xivec_source ){
  using namespace HighFive;
  const Idx nb = static_cast<Idx>( lattice.basePoints.size() );

  File f( fname, File::ReadWrite | File::Create | File::Truncate );

  // vertices [N,3] unit r_hat
  std::vector<std::vector<double>> verts( N, std::vector<double>(3) );
  for(Idx v=0; v<N; v++){
    verts[v][0] = lattice.vertices[v][0];
    verts[v][1] = lattice.vertices[v][1];
    verts[v][2] = lattice.vertices[v][2];
  }
  f.createDataSet( "/geometry/vertices", verts );

  // per-vertex QUADRATURE WEIGHTS [N] = spherical dual-cell area (dual.vols),
  // sum = 4pi. Required for the Ylm projection sum_x w_x Y_lm(x) f(x) (unbiased on
  // the non-uniform optimized geometry).
  assert( static_cast<Idx>(weights.size())==N );
  f.createDataSet( "/geometry/weights", weights );

  // basePoints [nb], baseTypes [nb]
  f.createDataSet( "/geometry/basePoints",
                   std::vector<int64_t>( lattice.basePoints.begin(), lattice.basePoints.end() ) );
  f.createDataSet( "/geometry/baseTypes",
                   std::vector<int64_t>( lattice.baseTypes.begin(), lattice.baseTypes.end() ) );

  // antipodal [N]
  f.createDataSet( "/geometry/antipodal",
                   std::vector<int64_t>( orbits.antipodal.begin(), orbits.antipodal.end() ) );

  // orbits [N,NIh]: orbits[x][ig] = index of g_ig . x
  std::vector<std::vector<int64_t>> orb( N, std::vector<int64_t>(NIh) );
  for(Idx x=0; x<N; x++)
    for(int ig=0; ig<NIh; ig++) orb[x][ig] = orbits.orbits[x][ig];
  f.createDataSet( "/geometry/orbits", orb );

  // b0_g_pairs [N,2]: (b0, g) with basePoints[b0] = g . x
  std::vector<std::vector<int64_t>> bg( N, std::vector<int64_t>(2) );
  for(Idx x=0; x<N; x++){
    bg[x][0] = orbits.b0_g_pairs[x].first;
    bg[x][1] = orbits.b0_g_pairs[x].second;
  }
  f.createDataSet( "/geometry/b0_g_pairs", bg );

  // rotations [NIh,3,3]: group rotation matrices (source-leg Wigner-D at large L)
  std::vector<std::vector<std::vector<double>>> rots(
      NIh, std::vector<std::vector<double>>(3, std::vector<double>(3)) );
  for(int ig=0; ig<NIh; ig++){
    const M3 mg = Ih.rotation( ig, orbits.ms, orbits.mt );
    for(int i=0; i<3; i++)
      for(int j=0; j<3; j++) rots[ig][i][j] = mg(i,j);
  }
  f.createDataSet( "/geometry/rotations", rots );

  const int Lval = static_cast<int>( std::llround( std::sqrt( (N-2)/10.0 ) ) );
  f.createAttribute( "L",   Lval );
  f.createAttribute( "N",   static_cast<int64_t>(N) );
  f.createAttribute( "nb",  static_cast<int64_t>(nb) );
  f.createAttribute( "NIh", static_cast<int>(NIh) );
  f.createAttribute( "geom", geom );
  f.createAttribute( "xivec_source", xivec_source );
  f.createAttribute( "code", std::string("s2ising chunk5") );
}


// ----- correlator file B: one per (geometry, coupling, stream); resizable, one
//       bin slab appended per write. -----
template<Idx N>
struct CorrH5 {
  HighFive::File file;
  Idx nb;

  CorrH5( const std::string& fname,
          const Idx nb_,
          const std::string& geom,
          const std::string& coupling,
          const int stream,
          const int seed,
          const int binsize,
          const int Nheatbath,
          const int Nwolff,
          const int Nrepeat,
          const std::string& geom_file )
    : file( fname, HighFive::File::ReadWrite | HighFive::File::Create | HighFive::File::OpenOrCreate )
    , nb(nb_)
  {
    using namespace HighFive;
    if( !file.exist("/corr/ss_corr") ){
      const size_t unb = static_cast<size_t>(nb);
      const size_t uN  = static_cast<size_t>(N);

      // bulk correlator SUMS stored as int32 (exact for binsize up to ~3e6; 2x
      // smaller than double), one-bin chunks with shuffle+gzip (the IR tail is
      // mostly small ints -> compresses well, losslessly).
      DataSetCreateProps p3;
      p3.add( Chunking( std::vector<hsize_t>{1, unb, uN} ) );
      p3.add( Shuffle() );
      p3.add( Deflate(6) );
      file.createDataSet<int32_t>( "/corr/ss_corr",
          DataSpace( {0,unb,uN}, {DataSpace::UNLIMITED,unb,uN} ), p3 );
      file.createDataSet<int32_t>( "/corr/epseps_corr",
          DataSpace( {0,unb,uN}, {DataSpace::UNLIMITED,unb,uN} ), p3 );

      DataSetCreateProps p2;
      p2.add( Chunking( std::vector<hsize_t>{1, unb} ) );
      p2.add( Shuffle() );
      p2.add( Deflate(6) );
      file.createDataSet<int32_t>( "/corr/s1",
          DataSpace( {0,unb}, {DataSpace::UNLIMITED,unb} ), p2 );
      file.createDataSet<int32_t>( "/corr/eps1",
          DataSpace( {0,unb}, {DataSpace::UNLIMITED,unb} ), p2 );

      // per-bin scalars (int64, one value/bin -> uncompressed): config count, the
      // total Wolff-flipped-spin count (~KFLIP*N*binsize), and #Wolff updates.
      DataSetCreateProps p1;
      p1.add( Chunking( std::vector<hsize_t>{1} ) );
      file.createDataSet<int64_t>( "/corr/nconf",
          DataSpace( {0}, {DataSpace::UNLIMITED} ), p1 );
      file.createDataSet<int64_t>( "/corr/cluster_sum",
          DataSpace( {0}, {DataSpace::UNLIMITED} ), p1 );
      file.createDataSet<int64_t>( "/corr/nwolff",
          DataSpace( {0}, {DataSpace::UNLIMITED} ), p1 );

      Group g = file.getGroup("/corr");
      g.createAttribute( "datatype", std::string("intsum") ); // sums, divide in analysis
      g.createAttribute( "geom", geom );
      g.createAttribute( "coupling", coupling );
      g.createAttribute( "stream", stream );
      g.createAttribute( "seed", seed );
      g.createAttribute( "binsize", binsize );
      g.createAttribute( "Nheatbath", Nheatbath );
      g.createAttribute( "Nwolff", Nwolff );
      g.createAttribute( "Nrepeat", Nrepeat );
      g.createAttribute( "nb", static_cast<int64_t>(nb) );
      g.createAttribute( "N", static_cast<int64_t>(N) );
      g.createAttribute( "geom_file", geom_file );
      file.flush();
    }
  }

  // number of completed bins already on disk (resume label).
  Idx nbin(){
    return static_cast<Idx>( file.getDataSet("/corr/ss_corr").getDimensions()[0] );
  }

  // append one bin: RAW int32 sums ss[nb*N], ee[nb*N], s1[nb], e1[nb], plus the
  // int64 per-bin scalars nconf, cluster_sum, nwolff. No division (done in analysis).
  void append( const int32_t* ss, const int32_t* ee,
               const int32_t* s1, const int32_t* e1,
               const int64_t nconf, const int64_t cluster_sum, const int64_t nwolff ){
    using namespace HighFive;
    const size_t unb = static_cast<size_t>(nb);
    const size_t uN  = static_cast<size_t>(N);

    DataSet d_ss = file.getDataSet("/corr/ss_corr");
    const size_t b = d_ss.getDimensions()[0];

    d_ss.resize( {b+1, unb, uN} );
    d_ss.select( {b,0,0}, {1,unb,uN} ).write_raw( ss );

    DataSet d_ee = file.getDataSet("/corr/epseps_corr");
    d_ee.resize( {b+1, unb, uN} );
    d_ee.select( {b,0,0}, {1,unb,uN} ).write_raw( ee );

    DataSet d_s1 = file.getDataSet("/corr/s1");
    d_s1.resize( {b+1, unb} );
    d_s1.select( {b,0}, {1,unb} ).write_raw( s1 );

    DataSet d_e1 = file.getDataSet("/corr/eps1");
    d_e1.resize( {b+1, unb} );
    d_e1.select( {b,0}, {1,unb} ).write_raw( e1 );

    DataSet d_nc = file.getDataSet("/corr/nconf");
    d_nc.resize( {b+1} );
    d_nc.select( {b}, {1} ).write_raw( &nconf );

    DataSet d_cl = file.getDataSet("/corr/cluster_sum");
    d_cl.resize( {b+1} );
    d_cl.select( {b}, {1} ).write_raw( &cluster_sum );

    DataSet d_nw = file.getDataSet("/corr/nwolff");
    d_nw.resize( {b+1} );
    d_nw.select( {b}, {1} ).write_raw( &nwolff );

    file.flush();
  }
};


// ----- accumulator (Obs<T>-style): meas per config, write_and_clear per bin. -----
template<Idx N>
struct ReducedCorr {
  const std::vector<Idx>& basePoints; // fundamental-domain source reps
  Idx nb;
  std::vector<Idx> orbit_id;          // [N] orbit index in [0,nb) per vertex (b0_g_pairs.first)
  std::vector<Idx> npts;              // [nb] members per orbit

  std::vector<int32_t> sum_ss;        // [nb*N] two-point SUM (row a*N+y); exact int
  std::vector<int32_t> sum_ee;        // [nb*N]
  std::vector<int32_t> sum_s1;        // [nb] orbit-summed one-point SUM
  std::vector<int32_t> sum_e1;        // [nb]
  long counter;                       // configs in current bin

  std::vector<int> sconf;             // [N] scratch: per-vertex spin (+-1)
  std::vector<int> econf;             // [N] scratch: per-vertex eps (int)

  ReducedCorr( const std::vector<Idx>& basePoints_,
               const std::vector<Idx>& orbit_id_ )
    : basePoints(basePoints_)
    , nb(static_cast<Idx>(basePoints_.size()))
    , orbit_id(orbit_id_)
    , npts(nb, 0)
    , sum_ss(nb*N, 0)
    , sum_ee(nb*N, 0)
    , sum_s1(nb, 0)
    , sum_e1(nb, 0)
    , counter(0)
    , sconf(N, 0)
    , econf(N, 0)
  {
    for(Idx y=0; y<N; y++){
      assert( orbit_id[y]>=0 && orbit_id[y]<nb );
      npts[orbit_id[y]]++;
    }
  }

  void clear(){
    std::fill( sum_ss.begin(), sum_ss.end(), 0 );
    std::fill( sum_ee.begin(), sum_ee.end(), 0 );
    std::fill( sum_s1.begin(), sum_s1.end(), 0 );
    std::fill( sum_e1.begin(), sum_e1.end(), 0 );
    counter = 0;
  }

  void meas( const SpinTri<N>& sp ){
    // per-vertex fields (disjoint writes -> safe to thread over y)
#ifdef _OPENMP
#pragma omp parallel for num_threads(nparallel) schedule(static)
#endif
    for(Idx y=0; y<N; y++){
      sconf[y] = sp.s(y);
      econf[y] = sp.eps(y);
    }
    // orbit-summed one-point. Reduction race on sum_s1/sum_e1 (many y -> same
    // orbit); O(N) and cheap, keep serial. Exact integer accumulation.
    for(Idx y=0; y<N; y++){
      sum_s1[ orbit_id[y] ] += sconf[y];
      sum_e1[ orbit_id[y] ] += econf[y];
    }
    // two-point: source in fundamental domain x sink over all vertices. This is
    // the O(nb*N)=O(N^2/|I_h|) hotspot at large L; each source a writes a disjoint
    // row sum_ss[a*N+.], so it threads over a without races. int32 accumulation is
    // exact (|partial| <= 36*binsize) and cache-friendlier than int64/double.
#ifdef _OPENMP
#pragma omp parallel for num_threads(nparallel) schedule(static)
#endif
    for(Idx a=0; a<nb; a++){
      const Idx x0 = basePoints[a];
      const int sx = sconf[x0];
      const int ex = econf[x0];
      int32_t* rss = &sum_ss[a*N];
      int32_t* ree = &sum_ee[a*N];
      for(Idx y=0; y<N; y++){
        rss[y] += sx*sconf[y];
        ree[y] += ex*econf[y];
      }
    }
    counter++;
  }

  // append the RAW int32 sums + int64 per-bin scalars (no division; the analysis
  // divides and forms the connected correlator in exact integer arithmetic), clear.
  void write_and_clear( CorrH5<N>& out, const int64_t cluster_sum, const int64_t nwolff ){
    out.append( sum_ss.data(), sum_ee.data(), sum_s1.data(), sum_e1.data(),
                static_cast<int64_t>(counter), cluster_sum, nwolff );
    clear();
  }
};
