// Chunk 1 geometry sandbox -- Phase A (read-only diagnostics).
//
// Purpose: exercise the EXISTING, trusted geometry + group machinery on the
// PRIMAL (triangular/simplicial) lattice, and lay the numbers next to Rohan's
// optimized barycentric data. No trusted header is modified; no vertex is moved.
//
// Validates, in order:
//   1. the primal RefinedIcosahedron builds (basePoints/baseTypes auto-filled),
//   2. Orbits constructs on the PRIMAL (all drivers currently use the dual),
//      i.e. GetFundPts assertion sum(npts)==nVertices passes,
//   3. #basePoints == #rows(xivec_L),
//   4. antipodal map is sane (vertices[antipodal[bp]] \approx -vertices[bp]).
//
// Build (see Makefile pattern): make chunk1_geometry_claude.o LLM=<L>
// Run:   ./chunk1_geometry_claude.o [xivec_file]

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <set>
#include <array>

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
#define nparallel 4
#endif

#ifndef LL
#define LL 2
#endif

#include "sphere.h"
#include "icosahedron.h"
#include "lattices_claude.h"
#include "groups.h"
#include "geometry_arm_claude.h"

constexpr int L = LL;
constexpr Idx N = 10*L*L+2;

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif


int main( int argc, char* argv[] ){
  std::cout << std::scientific << std::setprecision(16);

  // xivec (optimized barycentric) file: default = Rohan's q5, override via argv[1].
  std::string xivec_file = "/projectnb/qfe/misra/IsingS2/data/q5/xivec_"+std::to_string(L)+".dat";
  if(argc>=2) xivec_file = argv[1];

  std::cout << "# ==== Chunk 1 Phase A diagnostics ====" << std::endl;
  std::cout << "# L = " << L << ",  N = 10 L^2 + 2 = " << N << std::endl;

  // --------------------------------------------------------------------------
  // 1. build the primal lattice + group (verbatim from the existing drivers)
  RefinedIcosahedron lattice(L);
  assert( lattice.NVertices()==N );

  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;

  // --------------------------------------------------------------------------
  // 2. build Orbits on the PRIMAL (drivers do this on the dual). If GetFundPts'
  //    internal assertion sum(npts)==nVertices holds, the primal fundamental
  //    domain is complete.
  Orbits orbits( lattice.vertices,
                 lattice.basePoints,
                 lattice.baseTypes,
                 lattice, Ih, rot );

  std::cout << "# primal Orbits constructed (GetFundPts assertion passed)." << std::endl;
  std::cout << "# nBasePoints = " << lattice.basePoints.size() << std::endl;

  // --------------------------------------------------------------------------
  // 3. base-point inventory + count match to xivec
  std::vector<std::array<double,3>> xivec; // idx xi1 xi2
  {
    std::ifstream ifs( xivec_file );
    if(!ifs){
      std::cout << "# WARNING: could not open xivec file: " << xivec_file << std::endl;
    }
    else{
      double c0, c1, c2;
      while( ifs >> c0 >> c1 >> c2 ) xivec.push_back( std::array<double,3>{c0,c1,c2} );
      std::cout << "# xivec rows = " << xivec.size()
                << "  (file: " << xivec_file << ")" << std::endl;
    }
  }

  std::cout << "# base point inventory:  bp_idx  baseType  |r|   r_x r_y r_z" << std::endl;
  for(Idx b=0; b<static_cast<Idx>(lattice.basePoints.size()); b++){
    const Idx bp = lattice.basePoints[b];
    const int bt = lattice.baseTypes[b];
    const V3 r = lattice.vertices[bp];
    std::cout << "  " << bp
              << "  " << bt
              << "  " << r.norm()
              << "  " << r.transpose() << std::endl;
  }

  if( !xivec.empty() ){
    if( xivec.size()==lattice.basePoints.size() )
      std::cout << "# COUNT MATCH: #basePoints == #xivec rows." << std::endl;
    else
      std::cout << "# COUNT MISMATCH: #basePoints=" << lattice.basePoints.size()
                << "  #xivec=" << xivec.size() << std::endl;
  }

  // --------------------------------------------------------------------------
  // 4. antipodal sanity (renormalization condition uses the antipodal point)
  std::cout << "# antipodal check (dot should be \\approx -1):  bp  antipode  r.r_anti" << std::endl;
  const Idx nshow = std::min<Idx>( 5, static_cast<Idx>(lattice.basePoints.size()) );
  for(Idx b=0; b<nshow; b++){
    const Idx bp = lattice.basePoints[b];
    const Idx ap = orbits.antipodal[bp];
    const double dot = lattice.vertices[bp].dot( lattice.vertices[ap] );
    std::cout << "  " << bp << "  " << ap << "  " << dot << std::endl;
  }

  // --------------------------------------------------------------------------
  // Phase B.1: pin the xivec (xi1,xi2) -> r convention.
  //   (a) validate the xz-face translator against the trusted uniform vertices,
  //   (b) find which assignment of the fundamental-triangle corners
  //       {vertex, edge-midpoint, face-center} to Rohan's barycentric axes
  //       reproduces the base points (nearest-match residual ~ optimization scale).
  // All base points live in patch s=0 on the xz sub-face (j <= i).

  const V3 pA = lattice.icos[ lattice.patches[0][0] ];
  const V3 pB = lattice.icos[ lattice.patches[0][1] ];
  const V3 pD = lattice.icos[ lattice.patches[0][3] ];

  // (a) uniform self-consistency: r = project(pA + (i/L)(pB-pA) + (j/L)(pD-pB))
  double max_uniform_err = 0.0;
  for(Idx b=0; b<static_cast<Idx>(lattice.basePoints.size()); b++){
    const Idx bp = lattice.basePoints[b];
    const Coords c = lattice.idx2Coords(bp);
    const double a = 1.0*c[0]/L;
    const double bb = 1.0*c[1]/L;
    const V3 r = project( pA + a*(pB-pA) + bb*(pD-pB) );
    const double err = ( r - lattice.vertices[bp] ).norm();
    if(err>max_uniform_err) max_uniform_err = err;
  }
  std::cout << "# (a) uniform xz-translator max error vs vertices[bp] = " << max_uniform_err << std::endl;

  // (b) corner-assignment search for Rohan's barycentric axes.
  // Rohan (S2Routine.h): pos = xi0 r[0] + xi1 r[1] + xi2 r[2], then project;
  // r[0..2] = the three icosahedral-FACE vertices. File cols = (xi_max, xi_mid),
  // xi_min = 1 - xi_max - xi_mid. Search the 6 assignments of (max,mid,min) to (pA,pB,pD).
  std::array<V3,3> corners;
  corners[0] = pA;   // face vertex (already unit)
  corners[1] = pB;   // face vertex
  corners[2] = pD;   // face vertex
  const std::array<std::string,3> cname = { "pA", "pB", "pD" };
  const int perms[6][3] = { {0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0} };

  int best_p = -1;
  double best_max = 1.0e300;
  for(int p=0; p<6; p++){
    double pmax = 0.0;
    for(const auto& row : xivec){
      const double x1 = row[1];
      const double x2 = row[2];
      const double x3 = 1.0 - x1 - x2;
      const V3 r = project( x1*corners[perms[p][0]] + x2*corners[perms[p][1]] + x3*corners[perms[p][2]] );
      double dmin = 1.0e300;
      for(Idx b=0; b<static_cast<Idx>(lattice.basePoints.size()); b++){
        const double d = ( r - lattice.vertices[ lattice.basePoints[b] ] ).norm();
        if(d<dmin) dmin = d;
      }
      if(dmin>pmax) pmax = dmin;
    }
    std::cout << "#   perm  xi1->" << cname[perms[p][0]]
              << "  xi2->" << cname[perms[p][1]]
              << "  xi3->" << cname[perms[p][2]]
              << "   max nearest-dist = " << pmax << std::endl;
    if(pmax<best_max){ best_max = pmax; best_p = p; }
  }
  std::cout << "# (b) BEST: xi1->" << cname[perms[best_p][0]]
            << "  xi2->" << cname[perms[best_p][1]]
            << "  xi3->" << cname[perms[best_p][2]]
            << "   (max nearest-dist = " << best_max << ")" << std::endl;

  // --------------------------------------------------------------------------
  // Phase B.2: inject optimized geometry (header member + RefreshOrbits) and
  // compare triangle-area variance. Optimized should be MORE uniform (smaller var).

  // primal triangle list (topology identical for uniform/optimized).
  std::vector<std::set<Idx>> nbrs( lattice.NVertices() );
  for(Idx v=0; v<lattice.NVertices(); v++){
    if( v==lattice.idxS() || v==lattice.idxN() ) continue;
    const Coords n = lattice.idx2Coords(v);
    Coords np;
    for(int mu=0; mu<6; mu++){
      lattice.shift( np, n, mu );
      if( np[2]!=PatchIdxVoid ){
        const Idx w = lattice.idx(np);
        nbrs[v].insert(w);
        nbrs[w].insert(v);
      }
    }
  }
  std::set<std::array<Idx,3>> tris;
  for(Idx v=0; v<lattice.NVertices(); v++){
    for(const Idx n1 : nbrs[v]){
      if(n1<=v) continue;
      for(const Idx n2 : nbrs[v]){
        if(n2<=n1) continue;
        if( nbrs[n1].count(n2) ) tris.insert( std::array<Idx,3>{v,n1,n2} );
      }
    }
  }
  const double nT = static_cast<double>( tris.size() );
  std::cout << "# triangle count = " << tris.size() << "  (expected 20 L^2 = " << 20*L*L << ")" << std::endl;

  // uniform triangle-area moments
  double su = 0.0;
  double su2 = 0.0;
  for(const auto& t : tris){
    const V3 a = lattice.vertices[t[0]];
    const V3 b = lattice.vertices[t[1]];
    const V3 c = lattice.vertices[t[2]];
    const double A = 0.5*( (b-a).cross(c-a) ).norm();
    su += A;
    su2 += A*A;
  }
  const double meanU = su/nT;
  const double varU = su2/nT - meanU*meanU;

  // inject optimized geometry via the arm selector
  set_geometry_arm( lattice, orbits, GeomArm::Optimized, xivec_file );
  double maxoff = 0.0;
  for(Idx v=0; v<lattice.NVertices(); v++){
    const double e = std::abs( lattice.vertices[v].norm() - 1.0 );
    if(e>maxoff) maxoff = e;
  }
  std::cout << "# after injection: max | |r|-1 | = " << maxoff << std::endl;

  // optimized triangle-area moments (same triangle list)
  double so = 0.0;
  double so2 = 0.0;
  for(const auto& t : tris){
    const V3 a = lattice.vertices[t[0]];
    const V3 b = lattice.vertices[t[1]];
    const V3 c = lattice.vertices[t[2]];
    const double A = 0.5*( (b-a).cross(c-a) ).norm();
    so += A;
    so2 += A*A;
  }
  const double meanO = so/nT;
  const double varO = so2/nT - meanO*meanO;

  std::cout << "# area mean  uniform = " << meanU << "   optimized = " << meanO << std::endl;
  std::cout << "# area var   uniform = " << varU << "   optimized = " << varO << std::endl;
  std::cout << "# area var ratio optimized/uniform = " << varO/varU << std::endl;

  // --------------------------------------------------------------------------
  // C1: compare the injected optimized r against Rohan's rvec_L.dat (his frame),
  // up to a global rotation fixed by the 3 face corners (relative-rotation match).
  const std::string rvec_file = "/projectnb/qfe/misra/IsingS2/data/q5/rvec_"+std::to_string(L)+".dat";
  std::vector<V3> rr;
  {
    std::ifstream ifs( rvec_file );
    if(!ifs){
      std::cout << "# C1: cannot open " << rvec_file << std::endl;
    }
    else{
      int id;
      double x, y, z;
      while( ifs >> id >> x >> y >> z ){
        V3 p( x, y, z );
        rr.push_back( p/p.norm() );
      }
      std::cout << "# C1: rvec points = " << rr.size() << "  (file: " << rvec_file << ")" << std::endl;
    }
  }
  if( !rr.empty() ){
    // 3 corners of the rvec face = the mutually-farthest triple (icos vertices)
    int i0=-1, i1=-1, i2=-1;
    double best = -1.0;
    for(int i=0; i<static_cast<int>(rr.size()); i++){
      for(int j=i+1; j<static_cast<int>(rr.size()); j++){
        for(int k=j+1; k<static_cast<int>(rr.size()); k++){
          const double per = (rr[i]-rr[j]).norm() + (rr[i]-rr[k]).norm() + (rr[j]-rr[k]).norm();
          if(per>best){ best=per; i0=i; i1=j; i2=k; }
        }
      }
    }
    const V3 rc[3] = { rr[i0], rr[i1], rr[i2] };
    const V3 sc[3] = { pA, pB, pD };  // s2ising face-0 corners (already unit)

    // R maps rvec corners -> s2ising corners; try the 6 correspondences
    const int cp[6][3] = { {0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0} };
    double best_dev = 1.0e300;
    for(int p=0; p<6; p++){
      M3 A, B;
      for(int m=0; m<3; m++){
        B.col(m) = rc[ cp[p][m] ];
        A.col(m) = sc[m];
      }
      const M3 R = A * B.inverse();
      double dev = 0.0;
      for(Idx b=0; b<static_cast<Idx>(lattice.basePoints.size()); b++){
        const V3 s = lattice.vertices[ lattice.basePoints[b] ];
        double dmin = 1.0e300;
        for(const auto& q : rr){
          const double d = ( R*q - s ).norm();
          if(d<dmin) dmin = d;
        }
        if(dmin>dev) dev = dmin;
      }
      if(dev<best_dev) best_dev = dev;
    }
    std::cout << "# C1: max base-point deviation vs rvec (best rotation) = " << best_dev << std::endl;
  }

  std::cout << "# ==== done ====" << std::endl;
  return 0;
}
