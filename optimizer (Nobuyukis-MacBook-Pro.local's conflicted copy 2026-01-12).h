#pragma once



struct OptimizerBase{
  RefinedIcosahedronDual& dual;
  RefinedIcosahedron& simp;
  Sphere s2;
  std::vector<double> yns;

  OptimizerBase
  (
   RefinedIcosahedronDual& dual_
   )
    : dual(dual_)
    , simp(dual.simplicial)
    , yns(2*simp.NVertices())
    , s2()
  {
    fillCoordinates();
    update();
  }

  Idx size() const {
    // return 1; // 2*(simp.NVertices()-2);
    return 2*(simp.NVertices()-1);
  }

  void fillCoordinates(){
    for(Idx in=0; in<simp.NVertices(); in++){
      const V3& r = simp.vertices[in];
      yns[2*in] = s2.theta(r);
      yns[2*in+1] = s2.phi(r);
    }
  }

  void update(){
    updateSimp();
    updateDual();
  }

  void updateSimp(){
    for(Idx in=0; in<simp.NVertices(); in++) simp.vertices[in] = s2.r(yns[2*in], yns[2*in+1]);
  }

  void updateDual(){
    dual.FillPointsCircumCenterDual();
    dual.set_ell_link_volume();
    dual.set_vol();
    dual.set_site_volume();
  }
};






class AreaCostEvaluator : public OptimizerBase{
public:

  AreaCostEvaluator
  (
   RefinedIcosahedronDual& dual_
   )
    :  OptimizerBase(dual_)
  {}


  double cost( const double tol = 1.0e-10) {
    // return yns[0]*yns[0];
    updateSimp();
    updateDual();
    double var = 0.0;
    for(Idx if1=0; if1<dual.NVertices(); if1++){
      var += std::pow( dual.site_volumes[if1]-dual.mean_site_volume, 2 );
      // std::cout << "debug. " << dual.site_volumes[if1] << " " << dual.mean_site_volume << std::endl;
    }
    var /= dual.NVertices();
    return std::sqrt( var );
  }

};


