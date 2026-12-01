#pragma once

#include <vector>
#include <stack>
#include <random>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <string>
#include <cassert>

// Triangular-lattice Ising sampler: spins on the N=10L^2+2 simplicial VERTICES,
// with Wolff + heatbath using the per-edge triangular couplings from
// couplings_claude.h (exact via Kramers-Wannier, or affine). Direct port of the
// trusted ising.h dual Spin algorithm to the primal lattice: up to 6 neighbors
// (12 valence-5 sites) and per-edge L instead of 3 dual neighbors + dual beta.
// Include AFTER ising.h and couplings_claude.h.

enum class CouplingKind { Exact, Affine };

template<Idx N>
struct SpinTri {
  SpinField<N> s;
  std::vector<std::vector<Idx>> nbr;      // primal neighbors per vertex
  std::vector<std::vector<double>> Lnbr;  // coupling L per neighbor (aligned with nbr)
  std::vector<std::vector<double>> prej;  // exp(-2 L) Wolff reject prob (aligned)

  std::mt19937 gen;
  std::uniform_real_distribution<double> d01D;
  std::uniform_int_distribution<Idx> d0N;

  double dist01(){ return d01D(gen); }
  Idx dist0N(){ return d0N(gen); }

  SpinTri( RefinedIcosahedron& lattice,
           TriangularCouplings<N>& C,
           const CouplingKind kind,
           const int seed=0 )
    : s()
    , nbr(N)
    , Lnbr(N)
    , prej(N)
    , d01D(0.0, 1.0)
    , d0N(0, N-1)
  {
    // 1. primal neighbors via shift (+ reverse edges so valence-5 sites/poles fill)
    for(Idx v=0; v<lattice.NVertices(); v++){
      if( v==lattice.idxS() || v==lattice.idxN() ) continue;
      const Coords n = lattice.idx2Coords(v);
      Coords np;
      for(int mu=0; mu<6; mu++){
        lattice.shift(np, n, mu);
        if( np[2]!=PatchIdxVoid ){
          const Idx w = lattice.idx(np);
          insert_neighbor(v, w);
          insert_neighbor(w, v);
        }
      }
    }
    // 2. per-neighbor couplings from the chosen arm
    for(Idx v=0; v<N; v++){
      for(const Idx w : nbr[v]){
        const std::pair<Idx,Idx> e{ std::min(v,w), std::max(v,w) };
        const EdgeCoupling& ec = C.edges.at(e);
        const double L = (kind==CouplingKind::Exact) ? ec.L_exact : ec.L_affine;
        Lnbr[v].push_back( L );
        prej[v].push_back( std::exp(-2.0*L) );
      }
    }
    std::mt19937 gen0(seed);
    gen.seed( gen0() );
    s.set1();
  }

  void insert_neighbor( const Idx v, const Idx w ){
    if( std::find(nbr[v].begin(), nbr[v].end(), w)==nbr[v].end() ) nbr[v].push_back(w);
  }

  // checkpoint / resume (mirror ising.h Spin::ckpoint, ising.h:508):
  // spins -> <str>.lat (raw binary bool), RNG -> <str>.rng (mt19937 text state).
  void ckpoint( const std::string& str ) const {
    s.ckpoint(str);
    std::ofstream os( str+".rng", std::ios::out | std::ios::binary | std::ios::trunc );
    if(!os) assert(false);
    os << gen;
    os.close();
  }

  void read( const std::string& str ) {
    s.read(str);
    std::ifstream is( str+".rng", std::ios::in );
    if(!is) assert(false);
    is >> gen;
    is.close();
  }

  void heatbath(){
    for(Idx v=0; v<N; v++){
      double henv = 0.0;
      const std::vector<Idx>& nb = nbr[v];
      const std::vector<double>& Lv = Lnbr[v];
      for(size_t k=0; k<nb.size(); k++) henv += Lv[k]*s(nb[k]);
      const double p = std::exp(2.0*henv);
      if( dist01() < p/(1.0+p) ) s.set1(v);
      else s.set0(v);
    }
  }

  Idx wolff(){ // returns the cluster size (# flipped spins)
    std::vector<bool> in_cluster(N, false);
    std::stack<Idx> st;
    const Idx init = dist0N();
    in_cluster[init] = true;
    st.push(init);
    Idx csize = 0;
    while( !st.empty() ){
      const Idx p = st.top();
      st.pop();
      s.flip(p);
      csize++;
      const std::vector<Idx>& nb = nbr[p];
      const std::vector<double>& pr = prej[p];
      for(size_t k=0; k<nb.size(); k++){
        const Idx q = nb[k];
        if( s[q]==s[p] || in_cluster[q] ) continue;
        if( dist01() < pr[k] ) continue; // reject bond
        in_cluster[q] = true;
        st.push(q);
      }
    }
    return csize;
  }

  // Decorrelation block: nheat heatbath sweeps + a FIXED (state-independent) number of
  // Wolff updates. The count MUST NOT depend on the configuration: the old rule "run
  // Wolff until cumulative flipped >= kflip*N" made #updates depend on the cluster sizes
  // (which correlate with |m|), breaking stationarity / detailed balance and biasing the
  // ensemble. VERIFIED at L=4: adaptive -> wrong ss exponent ~0.17; fixed-count -> correct
  // ~0.27 (matches pure heatbath, pure Wolff, and the analytic curve). nwolff is set per L
  // from the measured <nwolff> of the (now-invalidated) adaptive runs
  // (L4~5, L16~7, L32~8, L64~10, L96~10, L128~11). cluster_sum accumulates flipped spins.
  long update_block( const int nheat, const int nwolff, long& cluster_sum ){
    for(int i=0; i<nheat; i++) heatbath();
    for(int i=0; i<nwolff; i++) cluster_sum += static_cast<long>( wolff() );
    return static_cast<long>(nwolff);
    // -- OLD (BUGGY) adaptive stopping, kept for reference:
    // const double target = kflip * static_cast<double>(N);
    // double flipped = 0.0;  long nw = 0;
    // while( flipped < target ){ const Idx cs = wolff();
    //   flipped += static_cast<double>(cs); cluster_sum += static_cast<long>(cs); nw++; }
    // return nw;
  }

  // observables
  double m() const {  // signed magnetization density
    long sum = 0;
    for(Idx v=0; v<N; v++) sum += s(v);
    return static_cast<double>(sum)/static_cast<double>(N);
  }
  double energy() const { // mean bond energy density: (1/N) sum_<ij> L s_i s_j
    double e = 0.0;
    for(Idx v=0; v<N; v++){
      const std::vector<Idx>& nb = nbr[v];
      const std::vector<double>& Lv = Lnbr[v];
      for(size_t k=0; k<nb.size(); k++){
        const Idx w = nb[k];
        if(w>v) e += Lv[k]*s(v)*s(w);
      }
    }
    return e/static_cast<double>(N);
  }

  // Energy-density operator at vertex x (Chunk 5, route b): unweighted bond sum
  // eps_x = \sum_{y \sim x} s_x s_y  (no per-edge coupling weight; user-chosen).
  // Lives at the vertex, same N points / r_hat as the s-s correlator. The
  // constant vacuum piece <eps> is stored separately in the measurement so the
  // analysis can form the CONNECTED eps-eps correlator; it only affects l=0.
  int eps( const Idx x ) const {
    int res = 0;
    const int sx = s(x);
    for(const Idx y : nbr[x]) res += sx * s(y);
    return res;
  }
};
