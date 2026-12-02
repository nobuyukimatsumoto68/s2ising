#pragma once

// Fixed copy of optimizer_symm.h (the user's I_h-symmetric primal optimizer, unfinished there; the
// original is left untouched). See s2ising_primal_opt_impl_plan_claude.md, "Symmetric arm".
//
// Parameters: the base points of the I_h fundamental wedge of patch 0 (RefinedIcosahedron::GetBasePoints,
// lattices_claude.h:491), in the user's orthonormal frames. A base point on a mirror plane keeps one frame
// component at 0, so it stays on its plane:
//   type 0: fixed (two or more mirror planes), 0 DOF
//   type 1 (a=b, plane perp. to AB): zeta frame (0, t), 1 DOF
//   type 2 (b=c, plane perp. to BD): xi frame (t, 0), 1 DOF
//   type 3 (c=0, plane O A B = icosahedron edge AB): eta frame, r = t eta0 + sqrt(1-t^2) eta1, 1 DOF
//   type 4 (interior): xi frame (u, v), 2 DOF
// The whole sphere is filled from the base points by Orbits::RefreshOrbits (groups_claude.h:475).
//
// Changes w.r.t. optimizer_symm.h:
//   - constructor takes the primal lattice and the dual separately (lattices_claude.h:597 holds the
//     primal by const reference, so the primal cannot be reached as non-const through the dual);
//     icos = the primal lattice itself (RefinedIcosahedron derives from Icosahedron)
//   - members basePoints / baseTypes declared (the original declared simpBasePoints / simpBaseTypes but
//     used basePoints / baseTypes)
//   - one index map if2pIdx, with an entry for EVERY base point (the original pushed only for types
//     1/2/4 but read if2pIdx.at(iff) over all base points); type 3 added with 1 DOF
//   - type-3 frame: the original tested r.zeta1 = 0 with zeta1 ~ D - (A+B)/2, which is not the normal of
//     the plane O A B; the eta frame (AB, A+B, A x B) is used instead
//   - init / CheckBasePoints / UpdateBasePoints read and write simp.vertices (the original used
//     dual.vertices); type-3 branch added; typo "first;90" removed
//   - update() = UpdateBasePoints, RefreshOrbits, CheckBasePoints, then the dual circumcenters and the
//     site volumes. The site volumes are computed here (same formula as lattices_claude.h:1284
//     set_site_volume) WITHOUT its 4\pi assert, so that an obtuse configuration can be detected and
//     reported by the driver instead of aborting (user decision (a), 2026-12-01)
//   - the leftover dual-lattice cost classes of optimizer_symm.h are not copied
//   - new cost class SymmAreaCostEvaluator: cost = std of the site volumes, as optimizer.h:70


using XiCoords = std::array<double,3>;
using ZetaCoords = std::array<double,3>;
using EtaCoords = std::array<double,3>;



struct OptimizerBase{
  RefinedIcosahedron& simp;
  RefinedIcosahedronDual& dual;
  const Icosahedron& icos;
  Orbits orbits;

  const BasePoints& basePoints;
  const BaseTypes& baseTypes;

  // both project onto the axes intersect with the center
  std::array<V3,3> xiHats;
  std::array<V3,3> zetaHats;
  std::array<V3,3> etaHats; // type 3: (AB, OE, normal of O A B)

  // pointers collecting all the coordinates
  std::vector<double> p;
  std::vector<Idx> if2pIdx; // [base point] -> first index in p

  // site volumes of the dual (= spherical triangle areas while all triangles are acute)
  std::vector<double> site_volumes;
  double sum_site_volume;
  double mean_site_volume;

  Idx size() const { return p.size(); }

  OptimizerBase
  (
   RefinedIcosahedron& simp_,
   RefinedIcosahedronDual& dual_,
   const FullIcosahedralGroup& Ih_,
   const Rotation& rot_
   )
    : simp(simp_)
    , dual(dual_)
    , icos(simp_)
    , orbits( simp.vertices,
              simp.basePoints,
              simp.baseTypes,
              simp, Ih_, rot_ )
    , basePoints( simp.basePoints )
    , baseTypes( simp.baseTypes )
    , sum_site_volume(0.0)
    , mean_site_volume(0.0)
  {
    Idx counter=0;
    if2pIdx.clear();
    for(Idx iff=0; iff<static_cast<Idx>(baseTypes.size()); iff++){
      const int type = baseTypes[iff];
      if2pIdx.push_back(counter);
      if(type==0) {
        // fixed, no parameter
      }
      else if(type==1) {
        counter++;
      }
      else if(type==2) {
        counter++;
      }
      else if(type==3) {
        counter++;
      }
      else if(type==4) {
        counter+=2;
      }
      else assert(false);
    }

    {
      // type0=fixed pts
      //
      //              D
      //             /|\
      //            / | \
      //           /  |  \
      //        G /   |   \ F
      //         /    |  % \
      // patch0 /     M     \
      //       / [2]% |      \
      //      /  %    |[1]    \
      //     / %      |        \
      //    A ------------------B
      //         [3]  E
      //
      // FUND: AEM
      // AB perp ED; AF perp BD
      //
      // xi0 = vec{AF}
      // xi1 = vec{BD} // r.xi1 = 0 if type2
      // xi2 = vec{OM}
      //
      // zeta0 = vec{AB} // r.zeta0 = 0 if type1
      // zeta1 = vec{ED}
      // zeta2 = vec{OM}
      //
      // eta0 = vec{AB}
      // eta1 = vec{OE}
      // eta2 = A x B   // r.eta2 = 0 if type3 (plane O A B)
      //
      const V3 pA = icos[icos.patches[0][0]];
      const V3 pB = icos[icos.patches[0][1]];
      const V3 pD = icos[icos.patches[0][3]];

      xiHats[0] = 0.5*(pB+pD)-pA;
      xiHats[0] /= xiHats[0].norm();
      xiHats[1] = pD-pB;
      xiHats[1] /= xiHats[1].norm();
      xiHats[2] = (pA+pB+pD)/3.0;
      xiHats[2] /= xiHats[2].norm();
      assert( std::abs(xiHats[0].dot(xiHats[1]))<1.0e-14 );
      assert( std::abs(xiHats[1].dot(xiHats[2]))<1.0e-14 );
      assert( std::abs(xiHats[2].dot(xiHats[0]))<1.0e-14 );

      zetaHats[0] = pB-pA;
      zetaHats[0] /= zetaHats[0].norm();
      zetaHats[1] = pD - 0.5*(pA+pB);
      zetaHats[1] /= zetaHats[1].norm();
      zetaHats[2] = xiHats[2];
      assert( std::abs(zetaHats[0].dot(zetaHats[1]))<1.0e-14 );
      assert( std::abs(zetaHats[1].dot(zetaHats[2]))<1.0e-14 );
      assert( std::abs(zetaHats[2].dot(zetaHats[0]))<1.0e-14 );

      etaHats[0] = zetaHats[0];
      etaHats[1] = pA+pB;
      etaHats[1] /= etaHats[1].norm();
      etaHats[2] = pA.cross(pB);
      etaHats[2] /= etaHats[2].norm();
      assert( std::abs(etaHats[0].dot(etaHats[1]))<1.0e-14 );
      assert( std::abs(etaHats[1].dot(etaHats[2]))<1.0e-14 );
      assert( std::abs(etaHats[2].dot(etaHats[0]))<1.0e-14 );
    }

    p.clear();
    p.resize( counter );

    init();
    update();
    CheckBasePoints();
  }

  void update(){
    UpdateBasePoints();
    orbits.RefreshOrbits();
    CheckBasePoints();
    dual.FillPointsCircumCenterDual();
    compute_site_volumes();
  }

  // same formula as lattices_claude.h:1284 RefinedIcosahedronDual::set_site_volume, without its 4\pi
  // assert: sum of the three unsigned spherical sub-triangles (dual site, primal link end points)
  void compute_site_volumes(){
    site_volumes.resize( dual.NVertices() );

    for(Idx if1=0; if1<dual.NVertices(); if1++){
      const FaceCoords f1 = dual.idx2FaceCoords( if1 );

      double v = 0.0;
      for(int df=0; df<3; df++){
        Coords pA, pB;
        dual.dual_simp_link(pA, pB, f1, df);
        const Idx iA = simp.idx(pA);
        const Idx iB = simp.idx(pB);

        const V3 x1 = dual.vertices[if1];
        const V3 xA = simp.vertices[iA];
        const V3 xB = simp.vertices[iB];

        const double areaA = sphericalarea(x1,xA,xB);
        v += areaA;
      }
      site_volumes[if1] = v;
    }

    sum_site_volume = 0.0;
    for(const double elem : site_volumes) {
      sum_site_volume += elem;
    }
    mean_site_volume = sum_site_volume / site_volumes.size();
  }

  XiCoords XiProjector( const V3& r ) const {
    XiCoords res;
    for(int mu=0; mu<3; mu++) res[mu] = r.dot(xiHats[mu]);
    return res;
  }

  V3 embedXi( const XiCoords& xi ) const {
    V3 tmp = V3::Zero();
    for(int mu=0; mu<3; mu++) tmp += xi[mu] * xiHats[mu];
    tmp /= tmp.norm();
    return tmp;
  }

  ZetaCoords ZetaProjector( const V3& r ) const {
    ZetaCoords res;
    for(int mu=0; mu<3; mu++) res[mu] = r.dot(zetaHats[mu]);
    return res;
  }

  V3 embedZeta( const ZetaCoords& zeta ) const {
    V3 tmp = V3::Zero();
    for(int mu=0; mu<3; mu++) tmp += zeta[mu] * zetaHats[mu];
    tmp /= tmp.norm();
    return tmp;
  }

  V3 embedEta( const EtaCoords& eta ) const {
    V3 tmp = V3::Zero();
    for(int mu=0; mu<3; mu++) tmp += eta[mu] * etaHats[mu];
    tmp /= tmp.norm();
    return tmp;
  }


  bool is_type1( const V3& r ) const {
    const double inner = r.dot( zetaHats[0] );
    return (std::abs(inner)<1.0e-14);
  }

  bool is_type2( const V3& r ) const {
    const double inner = r.dot( xiHats[1] );
    return (std::abs(inner)<1.0e-14);
  }

  bool is_type3( const V3& r ) const {
    // const double inner = r.dot( zetaHats[1] );
    const double inner = r.dot( etaHats[2] );
    return (std::abs(inner)<1.0e-14);
  }



  void init(){
    for(Idx iff=0; iff<static_cast<Idx>(basePoints.size()); iff++){
      const int type = baseTypes[iff];
      const V3 r = simp.vertices[ basePoints[iff] ];

      if(type==1) {
        assert( is_type1( r ) );

        const double first = 0.0;
        const double second = r.dot( zetaHats[1] );
        p[ if2pIdx.at(iff) ] = second;

        const V3 check = embedZeta( ZetaCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
      }
      else if(type==2) {
        assert( is_type2( r ) );

        const double first = r.dot( xiHats[0] );
        const double second = 0.0;
        p[ if2pIdx.at(iff) ] = first;

        const V3 check = embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
      }
      else if(type==3) {
        assert( is_type3( r ) );

        const double first = r.dot( etaHats[0] );
        p[ if2pIdx.at(iff) ] = first;

        const V3 check = embedEta( EtaCoords{ first, std::sqrt(1.0-first*first), 0.0 } );
        assert( (r-check).norm()<1.0e-14 );
      }
      else if(type==4) {
        const double first = r.dot( xiHats[0] );
        const double second = r.dot( xiHats[1] );
        p[ if2pIdx.at(iff) ] = first;
        p[ if2pIdx.at(iff)+1 ] = second;

        const V3 check = embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
      }
    }
  }


  void CheckBasePoints(){
    for(Idx iff=0; iff<static_cast<Idx>(basePoints.size()); iff++){
      const int type = baseTypes[iff];
      const V3 r = simp.vertices[ basePoints[iff] ];

      if(type==1) {
        assert( is_type1( r ) );
        const double first = 0.0;
        const double second = p[ if2pIdx.at(iff) ];
        const V3 check = embedZeta( ZetaCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
      }
      else if(type==2) {
        assert( is_type2( r ) );
        const double first = p[ if2pIdx.at(iff) ];
        const double second = 0.0;
        const V3 check = embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
      }
      else if(type==3) {
        assert( is_type3( r ) );
        const double first = p[ if2pIdx.at(iff) ];
        const V3 check = embedEta( EtaCoords{ first, std::sqrt(1.0-first*first), 0.0 } );
        assert( (r-check).norm()<1.0e-14 );
      }
      else if(type==4) {
        const double first = p[ if2pIdx.at(iff) ];
        const double second = p[ if2pIdx.at(iff)+1 ];
        const V3 check = embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
      }
    }
  }


  void UpdateBasePoints(){
    for(Idx iff=0; iff<static_cast<Idx>(basePoints.size()); iff++){
      const int type = baseTypes[iff];

      if(type==1) {
        const double first = 0.0;
        const double second = p[ if2pIdx.at(iff) ];
        simp.vertices[ basePoints[iff] ] = embedZeta( ZetaCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
      }
      else if(type==2) {
        const double first = p[ if2pIdx.at(iff) ];
        const double second = 0.0;
        simp.vertices[ basePoints[iff] ] = embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
      }
      else if(type==3) {
        const double first = p[ if2pIdx.at(iff) ];
        simp.vertices[ basePoints[iff] ] = embedEta( EtaCoords{ first, std::sqrt(1.0-first*first), 0.0 } );
      }
      else if(type==4) {
        const double first = p[ if2pIdx.at(iff) ];
        const double second = p[ if2pIdx.at(iff)+1 ];
        simp.vertices[ basePoints[iff] ] =  embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
      }
    }
  }

};




class SymmAreaCostEvaluator : public OptimizerBase{
public:

  SymmAreaCostEvaluator
  (
   RefinedIcosahedron& simp_,
   RefinedIcosahedronDual& dual_,
   const FullIcosahedralGroup& Ih_,
   const Rotation& rot_
   )
    :  OptimizerBase(simp_, dual_, Ih_, rot_)
  {}


  // true if every base point's frame coordinates stay inside the unit disk (sqrt argument >= 0);
  // outside, embed* would produce NaN vertices and the is_type* asserts would abort
  bool in_domain() const {
    for(Idx iff=0; iff<static_cast<Idx>(basePoints.size()); iff++){
      const int type = baseTypes[iff];
      double rad = 1.0;
      if(type==1 || type==2 || type==3) {
        const double t = p[ if2pIdx.at(iff) ];
        rad = 1.0 - t*t;
      }
      else if(type==4) {
        const double u = p[ if2pIdx.at(iff) ];
        const double v = p[ if2pIdx.at(iff)+1 ];
        rad = 1.0 - u*u - v*v;
      }
      if( !(rad>0.0) ) return false;
    }
    return true;
  }

  // same cost as optimizer.h:70 AreaCostEvaluator::cost (std of the site volumes)
  double cost() {
    if( !in_domain() ) return std::numeric_limits<double>::quiet_NaN();
    update();
    double var = 0.0;
    for(Idx if1=0; if1<static_cast<Idx>(site_volumes.size()); if1++){
      var += std::pow( site_volumes[if1]-mean_site_volume, 2 );
    }
    var /= site_volumes.size();
    return std::sqrt( var );
  }

};
