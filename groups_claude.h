#pragma once

#include <fstream>
#include <filesystem>
#include <string>
#include <cstdint>

constexpr int NIh = 120;



struct Rotation {
  std::array<M3, 3> J;

  Rotation(){
    // eps_{1ij}
    J[0] << 0., 0., 0.,
      0., 0., 1.,
      0., -1., 0.;
    // eps_{2ij}
    J[1] << 0., 0., -1.,
      0., 0., 0.,
      1., 0., 0.;
    // eps_{3ij}
    J[2] << 0., 1., 0.,
      -1., 0., 0.,
      0., 0., 0.;
  }

  M3 operator()( const V3& theta ) const {
    M3 expn = M3::Zero();
    for(int i=0; i<3; i++){
      expn -= theta[i]*J[i];
    }
    return expn.exp();
  }

};





struct FullIcosahedralGroup {

  using MultTable = std::vector<std::vector<int>>;
  using Rep = std::vector<Eigen::MatrixXcd>;

  MultTable tab;
  const int is;
  const int it;
  const int iu;

  std::vector<std::string> words;

  Rep reg;

  FullIcosahedralGroup( const std::string& tablefile,
                        const int is_,
                        const int it_,
                        const int iu_
                        )
    : is(is_)
    , it(it_)
    , iu(iu_)
  {
    ReadMultTable( tablefile );
    GetRegRepFromMultTable();

    const int ist = tab[is][it];

    {
      auto check = reg[is]*reg[is];
      double norm = ( check-Eigen::MatrixXcd::Identity(NIh,NIh) ).norm();
      assert( norm<1.0e-12 );
    }
    {
      auto check = reg[it]*reg[it]*reg[it];
      double norm = ( check-Eigen::MatrixXcd::Identity(NIh,NIh) ).norm();
      assert( norm<1.0e-12 );
    }
    {
      auto check = reg[ist]*reg[ist]*reg[ist]*reg[ist]*reg[ist];
      double norm = ( check-Eigen::MatrixXcd::Identity(NIh,NIh) ).norm();
      assert( norm<1.0e-12 );
    }
    {
      auto check = reg[iu]*reg[is]*reg[iu];
      double norm = ( check-reg[is] ).norm();
      assert( norm<1.0e-12 );
    }
    {
      auto check = reg[iu]*reg[it]*reg[iu];
      double norm = ( check-reg[it] ).norm();
      assert( norm<1.0e-12 );
    }

    GetIndependentWords();
  }


  void ReadMultTable( const std::string& filename ){
    tab.clear();

    // std::cout << "# reading simplicial points" << std::endl;
    std::ifstream file(filename);

    std::string str;
    while (std::getline(file, str)){
      std::istringstream iss(str);
      std::vector<int> row;
      for(int i=0; i<NIh; i++){
        int j; iss >> j;
        row.push_back(j);
      }
      tab.push_back( row );
    }
    assert( tab.size()==NIh );
  }


  void GetRegRepFromMultTable(){
    reg.clear();
    reg.resize(NIh);
    for(int g=0; g<NIh; g++){
      reg[g] = Eigen::MatrixXcd::Zero( NIh, NIh );
      for(int i=0; i<NIh; i++){
        reg[g]( tab[g][i], i ) = 1.0;
      }
    }
  }


  void GenerateRep(Rep& rep,
                   const Eigen::MatrixXcd& ms,
                   const Eigen::MatrixXcd& mt
                   ){
    const int nd=ms.cols();

    rep.clear();
    rep.resize(NIh);

    const auto mu = Eigen::MatrixXcd::Identity( nd, nd );

    for(int ig=0; ig<NIh; ig++){
      rep[ig] = Eigen::MatrixXcd::Identity( nd, nd );
      for(const char y : words[ig]) rep[ig] = rep[ig] * replace( y, ms, mt, mu );
    }

    // check
    for(int i=0; i<NIh; i++){
      for(int g=0; g<NIh; g++){
        assert( (rep[ tab[g][i] ] - rep[g] * rep[i]).norm()<1.0e-12 );
      }}
  }


  int replace( const char x ) const {
    if(x=='s') return is;
    else if(x=='t') return it;
    else if(x=='u') return iu;
    else {
      assert(false);
      return 0;
    }
  }

  Eigen::MatrixXcd replace( const char x,
              const Eigen::MatrixXcd& ms,
              const Eigen::MatrixXcd& mt,
              const Eigen::MatrixXcd& mu ) const {
    if(x=='s') return ms;
    else if(x=='t') return mt;
    else if(x=='u') return mu;
    else {
      assert(false);
      return Eigen::MatrixXcd::Zero(ms.rows(),ms.cols());
    }
  }

  M3 replace( const char x,
              const M3& ms,
              const M3& mt,
              const M3& mu ) const {
    if(x=='s') return ms;
    else if(x=='t') return mt;
    else if(x=='u') return mu;
    else {
      assert(false);
      return M3::Zero();
    }
  }

  void GetIndependentWords(){
    std::vector<std::string> words_tmp;
    std::vector<int> elems;

    words_tmp.push_back("");
    elems.push_back(0);

    words_tmp.push_back("u");
    elems.push_back(iu);

    Idx counter=0;
    bool flag=true;

    while(flag){
      bool flag2=false;

      for( const char x : {'s', 't'} ){
        std::string word = words_tmp[counter] + x;
        std::vector<int> trsl; // (word.size());
        for(const char y : word) trsl.push_back( replace(y) );

        int elem = 0;
        for(Idx i=0; i<trsl.size(); i++){
          elem = tab[elem][trsl[i]];
        }

        if(std::find(elems.begin(), elems.end(), elem) == elems.end()) {
          words_tmp.push_back(word);
          elems.push_back(elem);
          flag2 = flag2 || true;
        }
      } // end for x

      flag = flag2 || (counter!=words_tmp.size()-1);
      counter++;
    }

    words.clear();
    words.resize(words_tmp.size());

    for(Idx i=0; i<elems.size(); i++){
      words[elems[i]] = words_tmp[i];
    }
  }

  std::string print() const {
    std::stringstream ss;
    Idx counter=0;
    for(auto word : words){
      ss << counter << ": " << word << std::endl;
      counter++;
    }
    return ss.str();
  }

  M3 rotation( const int i,
               const M3& ms,
               const M3& mt ) const {
    assert( i<NIh );
    const M3 mu = -M3::Identity();

    M3 mat = M3::Identity();
    for(const char y : words[i]) mat = mat*replace(y, ms, mt, mu);

    return mat;
  }

};



struct Orbits {
  Vertices& vertices; // reference

  const BasePoints& basePoints; // [b0] -> in
  const BaseTypes& baseTypes;

  const Icosahedron& icos;
  const FullIcosahedralGroup& Ih;
  const Rotation& rot;
  const Idx nVertices;

  M3 ms, mt;
  std::vector<std::vector<Idx>> orbits;

  std::vector<std::pair<Idx,Idx>> b0_g_pairs; // [if]
  std::vector<Idx> npts; // [b0] // base pts idx

  std::vector<Idx> antipodal; // [if]

  Orbits(Vertices& vertices_,
         const BasePoints& basePoints_,
         const BaseTypes& baseTypes_,
         const Icosahedron& icos_,
         const FullIcosahedralGroup& Ih_,
         const Rotation& rot_,
         const std::array<int, 2>& link=std::array<int, 2>{0,1},
         const int ipatch=0,
         const std::string& cache_file="" )
    : vertices(vertices_)
    , basePoints(basePoints_)
    , baseTypes(baseTypes_)
    , icos(icos_)
    , Ih(Ih_)
    , rot(rot_)
    , nVertices(vertices.size())
    , b0_g_pairs(vertices.size())
    , npts(basePoints.size(), 0)
    , antipodal(vertices.size())
    , orbits(vertices.size(), std::vector<Idx>(NIh))
  {
    {
      // s
      const V3 p0 = icos[link[0]];
      const V3 p1 = icos[link[1]];
      V3 theta = project( p0+p1 );
      theta *= M_PI;
      ms = rot(theta);
      assert( (ms*ms-M3::Identity()).norm()<1.0e-13 );
    }
    {
      // t
      const V3 pa = icos[icos.patches[ipatch][0]];
      const V3 pb = icos[icos.patches[ipatch][1]];
      const V3 pd = icos[icos.patches[ipatch][3]];
      V3 theta = project( pa+pb+pd );
      theta *= 2.0*M_PI/3.0;

      mt = rot(theta);
      assert( (mt*mt*mt-M3::Identity()).norm()<1.0e-13 );
    }
    {
      const M3 mst = ms*mt;
      assert( (mst*mst*mst*mst*mst-M3::Identity()).norm()<1.0e-13 );
    }

    // The primal orbit table (orbits/b0_g_pairs/npts/antipodal) is computed on the
    // UNIFORM geometry and depends only on L (optimized positions are applied later
    // via RefreshOrbits, reusing this same index table). So it is identical across
    // all 4 arms + streams of a given L and worth caching: GetOrbits is O(N^2*|I_h|)
    // (~min at L=128). ms/mt are cheap and always recomputed above.
    if( !cache_file.empty() && load_cache(cache_file) ){
      // loaded from cache; skip the expensive rebuild.
    } else {
      GetOrbits();
      GetFundPts();
      GetAntipodal();
      if( !cache_file.empty() ) save_cache(cache_file);
    }
  }

  // ---- orbit-table cache (raw binary; shared per L across arms/streams) ----
  // Layout: int64 {N, nb, NIh}, then orbits[N*NIh], b0_g_pairs[N*2], npts[nb],
  // antipodal[N] as int64. Validated on load against the current N/nb/NIh.
  bool load_cache( const std::string& fname ){
    std::ifstream ifs( fname, std::ios::binary );
    if(!ifs) return false;
    std::int64_t hN=0, hnb=0, hnih=0;
    ifs.read( reinterpret_cast<char*>(&hN), 8 );
    ifs.read( reinterpret_cast<char*>(&hnb), 8 );
    ifs.read( reinterpret_cast<char*>(&hnih), 8 );
    if(!ifs) return false;
    if( hN!=static_cast<std::int64_t>(nVertices) ||
        hnb!=static_cast<std::int64_t>(basePoints.size()) || hnih!=NIh ) return false;
    for(Idx i=0; i<nVertices; i++){
      orbits[i].resize(NIh);
      ifs.read( reinterpret_cast<char*>(orbits[i].data()), NIh*sizeof(Idx) );
    }
    for(Idx i=0; i<nVertices; i++){
      std::int64_t b=0, g=0;
      ifs.read( reinterpret_cast<char*>(&b), 8 );
      ifs.read( reinterpret_cast<char*>(&g), 8 );
      b0_g_pairs[i] = std::pair<Idx,Idx>{ b, g };
    }
    npts.assign( basePoints.size(), 0 );
    ifs.read( reinterpret_cast<char*>(npts.data()), npts.size()*sizeof(Idx) );
    antipodal.resize(nVertices);
    ifs.read( reinterpret_cast<char*>(antipodal.data()), nVertices*sizeof(Idx) );
    return static_cast<bool>(ifs);
  }

  void save_cache( const std::string& fname ) const {
    namespace fs = std::filesystem;
    const fs::path p(fname);
    if( p.has_parent_path() ){
      std::error_code ec;
      fs::create_directories( p.parent_path(), ec );
    }
    const std::string tmp = fname + ".tmp" + std::to_string(nVertices);
    std::ofstream of( tmp, std::ios::binary | std::ios::trunc );
    if(!of) return;
    const std::int64_t hN = nVertices;
    const std::int64_t hnb = basePoints.size();
    const std::int64_t hnih = NIh;
    of.write( reinterpret_cast<const char*>(&hN), 8 );
    of.write( reinterpret_cast<const char*>(&hnb), 8 );
    of.write( reinterpret_cast<const char*>(&hnih), 8 );
    for(Idx i=0; i<nVertices; i++)
      of.write( reinterpret_cast<const char*>(orbits[i].data()), NIh*sizeof(Idx) );
    for(Idx i=0; i<nVertices; i++){
      const std::int64_t b=b0_g_pairs[i].first, g=b0_g_pairs[i].second;
      of.write( reinterpret_cast<const char*>(&b), 8 );
      of.write( reinterpret_cast<const char*>(&g), 8 );
    }
    of.write( reinterpret_cast<const char*>(npts.data()), npts.size()*sizeof(Idx) );
    of.write( reinterpret_cast<const char*>(antipodal.data()), nVertices*sizeof(Idx) );
    of.close();
    if(!of) return;
    // atomic publish (own cache file; not user data). Leaves the .tmp untouched
    // on failure (reused per L; no delete).
    std::error_code ec;
    fs::rename( tmp, fname, ec );
  }

  Idx nbase() const { return npts.size(); }

  auto operator[](const Idx i) const { return orbits[i]; }

  bool is_identical( const V3& x, const V3& y, const double tol=1.0e-12 ) const {
    const double norm = (x-y).norm();
    return norm < tol;
  }

  void GetOrbits(){
    // match each rotated vertex g.x to its NEAREST lattice vertex (robust to fp;
    // the match is exact to ~1e-15 for the icosahedral geometry).
#ifdef _OPENMP
#pragma omp parallel for num_threads(nparallel)
#endif
    for(Idx ix=0; ix<vertices.size(); ix++){
      const V3& x = vertices[ix];
      std::vector<Idx>& orbit = orbits[ix];

      for(int ig=0; ig<NIh; ig++){
        const V3 gx = Ih.rotation(ig, ms, mt)*x;

        Idx best = 0;
        double dmin = 1.0e300;
        for(Idx iy=0; iy<nVertices; iy++){
          const double d = (gx-vertices[iy]).norm();
          if( d<dmin ){
            dmin = d;
            best = iy;
          }
        }
        orbit[ig] = best;
      }
    } // for ix
  }

  void GetFundPts(){
    for(Idx if1=0; if1<nVertices; if1++){
      const auto& orbit = orbits[if1];
      bool is_found = false;
      for(Idx g=0; g<NIh; g++){
        for(Idx b0=0; b0<static_cast<Idx>(basePoints.size()); b0++){
          if(basePoints[b0]==orbit[g]) {
            b0_g_pairs[if1] = std::pair<Idx,Idx>{b0,g};
            is_found = true;
            break;
          }
        }
        if(is_found) break;
      }
      if(!is_found) assert(false);
    } // end if1

    for(const auto& b0_g : b0_g_pairs) npts[b0_g.first]++;
    Idx sum=0;
    for(Idx elem : npts) sum+=elem;
    assert(sum==nVertices);
  }

  void GetAntipodal(){
    for(Idx if1=0; if1<nVertices; if1++){
      antipodal[if1] = orbits[if1][Ih.iu];
    }
  }



  void RefreshOrbits(){ // for opt
    for(const Idx in : basePoints){
      const V3 r = vertices[in];
      const auto orbit = orbits[in];

      for(int ig=0; ig<NIh; ig++){
        const M3 mg = Ih.rotation(ig, ms, mt);
        const V3 gr = mg*r;
        const Idx igr = orbit[ig];
        if(in!=igr) vertices[igr] = gr;
      }
    }
  }

  std::string print() const {
    std::stringstream ss;
    Idx counter=0;
    for(const auto& orbit : orbits){
      ss << counter << ": ";
      for(const auto& ix : orbit){
        ss << ix << " ";
      }
      ss << std::endl;
      counter++;
    }
    return ss.str();
  }

  std::string print_orbitsize() const {
    std::stringstream ss;
    for(Idx b0=0; b0<nbase(); b0++) ss << npts[b0] << std::endl;
    return ss.str();
  }

};
