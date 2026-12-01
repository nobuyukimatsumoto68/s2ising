#pragma once


using XiCoords = std::array<double,3>;
using ZetaCoords = std::array<double,3>;



struct OptimizerBase{
  RefinedIcosahedronDual& dual;
  RefinedIcosahedron& simp;
  const Icosahedron& icos;
  Orbits orbits;

  const BasePoints& simpBasePoints;
  const BaseTypes& simpBaseTypes;

  // both project onto the axes intersect with the center
  std::array<V3,3> xiHats;
  std::array<V3,3> zetaHats;

  // pointers collecting all the coordinates
  std::vector<double> p;
  std::vector<Idx> if2pIdx;

  Idx size() const { return p.size(); }

  OptimizerBase
  (
   RefinedIcosahedronDual& dual_,
   // const Icosahedron& icos_,
   const FullIcosahedralGroup& Ih_,
   const Rotation& rot_
   )
    : dual(dual_)
    , simp(dual.simplicial)
    , orbits( simp.vertices,
              simp.basePoints,
              simp.baseTypes,
              simp, Ih_, rot_ )
    , basePoints( simp.basePoints )
    , baseTypes( simp.baseTypes )
  {
    Idx counter=0;
    in2pIdx.clear();
    for(Idx in=0; in<baseTypes.size(); in++){
      const int type = baseTypes[in];
      if(type==1) {
        in2pIdx.push_back(counter);
        counter++;
      }
      else if(type==2) {
        in2pIdx.push_back(counter);
        counter++;
      }
      else if(type==4) {
        in2pIdx.push_back(counter);
        counter+=2;
      }
      else if(type!=0) assert(false);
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
      // zeta1 = vec{ED} // r.zeta1 = 0 if type3
      // zeta2 = vec{OM}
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
      assert( xiHats[0].dot(xiHats[1])<1.0e-14 );
      assert( xiHats[1].dot(xiHats[2])<1.0e-14 );
      assert( xiHats[2].dot(xiHats[0])<1.0e-14 );

      zetaHats[0] = pB-pA;
      zetaHats[0] /= zetaHats[0].norm();
      zetaHats[1] = pD - 0.5*(pA+pB);
      zetaHats[1] /= zetaHats[1].norm();
      zetaHats[2] = xiHats[2];
      assert( zetaHats[0].dot(zetaHats[1])<1.0e-14 );
      assert( zetaHats[1].dot(zetaHats[2])<1.0e-14 );
      assert( zetaHats[2].dot(zetaHats[0])<1.0e-14 );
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


  bool is_type1( const V3& r ) const {
    const double inner = r.dot( zetaHats[0] );
    return (std::abs(inner)<1.0e-14);
  }

  bool is_type2( const V3& r ) const {
    const double inner = r.dot( xiHats[1] );
    return (std::abs(inner)<1.0e-14);
  }

  bool is_type3( const V3& r ) const {
    const double inner = r.dot( zetaHats[1] );
    return (std::abs(inner)<1.0e-14);
  }



  void init(){
// #ifdef _OPENMP
// #pragma omp parallel for num_threads(Comp::NPARALLEL)
// #endif
    for(Idx iff=0; iff<basePoints.size(); iff++){
      const int type = baseTypes[iff];
      const V3 r = dual.vertices[ basePoints[iff] ];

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

        const double first = r.dot( zetaHats[0] ); // ;
        const double second = 0.0;
        p[ if2pIdx.at(iff) ] = first;90

        const V3 check = embedXi( ZetaCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
        // @@@@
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
// #ifdef _OPENMP
// #pragma omp parallel for num_threads(Comp::NPARALLEL)
// #endif
    for(Idx iff=0; iff<basePoints.size(); iff++){
      const int type = baseTypes[iff];
      const V3 r = dual.vertices[ basePoints[iff] ];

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
      else if(type==4) {
        const double first = p[ if2pIdx.at(iff) ];
        const double second = p[ if2pIdx.at(iff)+1 ];
        const V3 check = embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
        assert( (r-check).norm()<1.0e-14 );
      }
    }
  }


  void UpdateBasePoints(){
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for(Idx iff=0; iff<basePoints.size(); iff++){
      const int type = baseTypes[iff];

      if(type==1) {
        const double first = 0.0;
        const double second = p[ if2pIdx.at(iff) ];
        dual.vertices[ basePoints[iff] ] = embedZeta( ZetaCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
      }
      else if(type==2) {
        const double first = p[ if2pIdx.at(iff) ];
        const double second = 0.0;
        dual.vertices[ basePoints[iff] ] = embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
      }
      else if(type==4) {
        const double first = p[ if2pIdx.at(iff) ];
        const double second = p[ if2pIdx.at(iff)+1 ];
        dual.vertices[ basePoints[iff] ] =  embedXi( XiCoords{ first, second, std::sqrt(1.0-first*first-second*second) } );
      }
    }
  }

};




class DualLatticeAngleCostEvaluator : public DualLatticeOptimizerBase{
public:

  // <CAB
  // https://www.johndcook.com/blog/spherical_trigonometry/
  double sphericalAngle( const V3& rC, const V3& rA, const V3& rB ) const {
    const double b = arcLength(rC, rA);
    const double c = arcLength(rA, rB);
    const double a = arcLength(rB, rC);

    const double numer = std::cos(a)-std::cos(b)*std::cos(c);
    const double denom = std::sin(b)*std::sin(c);
    return std::acos(numer/denom);
  }


  DualLatticeAngleCostEvaluator
  (
   RefinedIcosahedronDual& dual_,
   const Icosahedron& icos_,
   const FullIcosahedralGroup& Ih_,
   const Rotation& rot_
   )
    :  DualLatticeOptimizerBase(dual_, icos_, Ih_, rot_)
  {}


  double cost( const double tol = 1.0e-10) const {
    double sqrd = 0.0;

    for(const Idx iff : basePoints){

      const V3 rf = dual.vertices[iff];
      const FaceCoords nf = dual.idx2FaceCoords( iff );

      FaceCoords nfA, nfB, nfC;
      if(nf[3]==XZ){
        dual.shiftPA( nfA, nf );
        dual.shiftPB( nfB, nf );
        dual.shiftPC( nfC, nf );
      }
      else if(nf[3]==ZY){
        dual.shiftMA( nfA, nf );
        dual.shiftMB( nfB, nf );
        dual.shiftMC( nfC, nf );
      }
      else assert(false);

      const V3 rfA = dual.vertices[dual.idx(nfA)];
      const V3 rfB = dual.vertices[dual.idx(nfB)];
      const V3 rfC = dual.vertices[dual.idx(nfC)];

      const double A0B = sphericalAngle( rfA, rf, rfB );
      const double B0C = sphericalAngle( rfB, rf, rfC );
      const double C0A = sphericalAngle( rfC, rf, rfA );

      // std::cout << "debug. angles = " << A0B << " " << B0C << " " << C0A << std::endl;
      // std::cout << "debug. sum-2Pi = " << A0B+B0C+C0A-2.0*M_PI << std::endl;
      // assert( std::abs( A0B+B0C+C0A-2.0*M_PI ) < tol );
      if( std::abs( A0B+B0C+C0A-2.0*M_PI ) > tol ){
        std::cout << "debug. angles = " << A0B << " " << B0C << " " << C0A << std::endl;
        std::cout << "debug. sum-2Pi = " << A0B+B0C+C0A-2.0*M_PI << std::endl;
        sqrd += basePoints.size()*basePoints.size();
      }

      const double diff1 = A0B - 2.0*M_PI/3.0;
      const double diff2 = B0C - 2.0*M_PI/3.0;
      const double diff3 = C0A - 2.0*M_PI/3.0;
      sqrd += diff1*diff1;
      sqrd += diff2*diff2;
      sqrd += diff3*diff3;
    }
    return std::sqrt( sqrd/basePoints.size() );
  }

};




class DualLatticeAreaCostEvaluator : public DualLatticeOptimizerBase{
public:

  // <CAB
  // https://www.johndcook.com/blog/spherical_trigonometry/
  double sphericalAngle( const V3& rC, const V3& rA, const V3& rB ) const {
    const double b = arcLength(rC, rA);
    const double c = arcLength(rA, rB);
    const double a = arcLength(rB, rC);

    const double numer = std::cos(a)-std::cos(b)*std::cos(c);
    const double denom = std::sin(b)*std::sin(c);
    return std::acos(numer/denom);
  }


  DualLatticeAreaCostEvaluator
  (
   RefinedIcosahedronDual& dual_,
   const Icosahedron& icos_,
   const FullIcosahedralGroup& Ih_,
   const Rotation& rot_
   )
    :  DualLatticeOptimizerBase(dual_, icos_, Ih_, rot_)
  {}


  double cost( const double tol = 1.0e-10) const {
    double sqrd = 0.0;

    for(const Idx if1 : basePoints){

      const V3 rf = dual.vertices[if1];

      double area = 0.0;
      for(int df=0; df<3; df++){
        if2 = shift(if1, df);

        simp pA, pB;
        area iAB;
      }


      const FaceCoords nf = dual.idx2FaceCoords( iff );

      FaceCoords nfA, nfB, nfC;
      if(nf[3]==XZ){
        dual.shiftPA( nfA, nf );
        dual.shiftPB( nfB, nf );
        dual.shiftPC( nfC, nf );
      }
      else if(nf[3]==ZY){
        dual.shiftMA( nfA, nf );
        dual.shiftMB( nfB, nf );
        dual.shiftMC( nfC, nf );
      }
      else assert(false);

      const V3 rfA = dual.vertices[dual.idx(nfA)];
      const V3 rfB = dual.vertices[dual.idx(nfB)];
      const V3 rfC = dual.vertices[dual.idx(nfC)];

      const double A0B = sphericalAngle( rfA, rf, rfB );
      const double B0C = sphericalAngle( rfB, rf, rfC );
      const double C0A = sphericalAngle( rfC, rf, rfA );

      // std::cout << "debug. angles = " << A0B << " " << B0C << " " << C0A << std::endl;
      // std::cout << "debug. sum-2Pi = " << A0B+B0C+C0A-2.0*M_PI << std::endl;
      // assert( std::abs( A0B+B0C+C0A-2.0*M_PI ) < tol );
      if( std::abs( A0B+B0C+C0A-2.0*M_PI ) > tol ){
        std::cout << "debug. angles = " << A0B << " " << B0C << " " << C0A << std::endl;
        std::cout << "debug. sum-2Pi = " << A0B+B0C+C0A-2.0*M_PI << std::endl;
        sqrd += basePoints.size()*basePoints.size();
      }

      const double diff1 = A0B - 2.0*M_PI/3.0;
      const double diff2 = B0C - 2.0*M_PI/3.0;
      const double diff3 = C0A - 2.0*M_PI/3.0;
      sqrd += diff1*diff1;
      sqrd += diff2*diff2;
      sqrd += diff3*diff3;
    }
    return std::sqrt( sqrd/basePoints.size() );
  }

};


