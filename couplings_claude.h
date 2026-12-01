#pragma once

#include <map>
#include <utility>
#include <cmath>
#include <algorithm>

// Per-simplicial-edge triangular Ising couplings for the 2x2 coupling axis.
// Include AFTER ising.h. Both couplings live on the TRIANGLE (simplicial) lattice,
// keyed by the crossing dual directed-link index il (deduplicated to one value per
// undirected simplicial edge {min,max}). Cite:
//   exact  : Kramers-Wannier of the hex coupling \tilde\beta (= ising.beta[il],
//            s2ising-4.pdf Eqs. IV.5/IV.9). EMT proceedings arXiv:2502.00512 Eq.(9):
//            tanh K_nm = exp(-2 L_ij) with K = hex = \tilde\beta, L = triangle
//            -> L_exact = -(1/2) log( tanh(\tilde\beta) ).
//   affine : native triangle, affine conjecture arXiv:2407.00459 Eq.(38) with
//            ell* = summed (both-triangle) dual edge, arXiv:2503.05621 Fig.1:
//            L_affine = (1/2) asinh( ell*/ell ),  ell* = dual.ells[il],
//            ell = arcLength( crossing simplicial edge (iA,iB) ).
struct EdgeCoupling {
  double ell;       // primal edge arclength
  double ellstar;   // dual edge arclength (summed, both triangles)
  double beta_hex;  // hex \tilde\beta (ising.beta[il])
  double L_exact;   // -0.5 log(tanh(beta_hex))
  double L_affine;  // 0.5 asinh(ell*/ell)
};

template<Idx N>
struct TriangularCouplings {
  std::map<std::pair<Idx,Idx>, EdgeCoupling> edges;  // one entry per undirected simplicial edge

  TriangularCouplings( RefinedIcosahedron& lattice,
                       RefinedIcosahedronDual& dual,
                       Ising<N>& ising ){
    for(Idx il=0; il<dual.NDirectedLinks(); il++){
      const DirectedLink dl = dual.directedlinkidx2DirectedLink(il);
      const Idx if1 = dl.first;
      const int df = dl.second;
      const FaceCoords f1 = dual.idx2FaceCoords(if1);

      Coords pA, pB;
      dual.dual_simp_link(pA, pB, f1, df);
      const Idx iA = lattice.idx(pA);
      const Idx iB = lattice.idx(pB);
      const std::pair<Idx,Idx> edge{ std::min(iA,iB), std::max(iA,iB) };
      if( edges.count(edge) ) continue;

      EdgeCoupling ec;
      ec.ell = arcLength( lattice.vertices[iA], lattice.vertices[iB] );
      ec.ellstar = dual.ells[il];
      ec.beta_hex = ising.beta[il];
      ec.L_exact  = -0.5*std::log( std::tanh(ec.beta_hex) );
      ec.L_affine =  0.5*std::asinh( ec.ellstar/ec.ell );
      edges[edge] = ec;
    }
  }

  Idx nedges() const { return static_cast<Idx>( edges.size() ); }
};
