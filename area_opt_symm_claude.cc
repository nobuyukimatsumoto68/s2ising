// I_h-symmetric primal area optimizer: driver (s2ising_primal_opt_impl_plan_claude.md, "Symmetric arm",
// chunks S1 + S2). Optimizer: optimizer_symm_claude.h (fixed copy of the user's optimizer_symm.h).
// Cost: std of the dual site volumes (as the user's optimizer.h:70). Driver logic follows
// area_opt2_claude.cc (Nelder-Mead passes with restarts, obtuse stop, saved vertices).
//
// S1 checks (run first; the program exits with code 2 if one fails):
//   - number of parameters == N_DOF from the sorted-triple count (2 DOF for an orbit off all mirror
//     planes, 1 on exactly one of a=b, b=c, c=0, 0 otherwise)
//   - the initial parameters reproduce a freshly built uniform lattice
// S2: Nelder-Mead (GSL nmsimplex2) with restarts; at the first obtuse (or non-finite) best point the run
//   stops, reports FAILURE (exit code 3), saves that configuration, and returns the last all-acute point.
//
// Sources: Nelder-Mead: J. A. Nelder and R. Mead, Comput. J. 7 (1965) 308;
//          restarts: C. T. Kelley, SIAM J. Optim. 10 (1999) 43.
//
// Usage: ./area_opt_symm_claude_L<L>.o [nprint] [nrestart_max]
// Outputs: area_opt_symm_vertices_uniform_L<L>_claude.dat, area_opt_symm_vertices_L<L>_claude.dat,
//          area_opt_symm_params_L<L>_claude.dat, and on failure area_opt_symm_vertices_obtuse_L<L>_claude.dat

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <set>
#include <array>
#include <limits>
#include <cstdlib>
#include <cstdio>
#include <complex>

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
#define nparallel 1
#endif

#ifndef LL
#define LL 4
#endif

#include "sphere.h"
#include "icosahedron.h"
#include "lattices_claude.h"
#include "groups_claude.h"
#include "optimizer_symm_claude.h"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_multimin.h>

#ifndef _OPENMP
int omp_get_thread_num(){ return 0; }
#endif


// number of cost evaluations that returned a non-finite value (parameters outside the unit disk, or
// NaN from sphericalarea at a degenerate circumcenter sub-triangle)
static long n_nonfinite = 0;

double my_f (const gsl_vector *v, void *params){
  SymmAreaCostEvaluator *opt = (SymmAreaCostEvaluator *)params;

  for(Idx i=0; i<opt->size(); i++) {
    opt->p[i] = gsl_vector_get(v, i);
  }

  const double f = opt->cost();
  if( !std::isfinite(f) ) n_nonfinite++;
  return f;
}


int main(int argc, char* argv[]){

  const int L = LL;

  // return GSL errors as status codes instead of aborting
  gsl_set_error_handler_off();

  int nprint = 1000;
  if(argc>=2) nprint = std::atoi(argv[1]);

  int nrestart_max = 20;
  if(argc>=3) nrestart_max = std::atoi(argv[2]);

  std::cout << std::scientific << std::setprecision(16);

  RefinedIcosahedron lattice(L);
  FullIcosahedralGroup Ih( "multtablemathematica.dat", 3, 19, 60 );
  Rotation rot;
  RefinedIcosahedronDual dual(lattice);
  SymmAreaCostEvaluator opt(lattice, dual, Ih, rot);

  // ---- S1 checks ----
  // (1) parameter count vs the sorted-triple count
  Idx ndof_expected = 0;
  for(int a=L; a>=0; a--){
    for(int b=a; b>=0; b--){
      const int c = L-a-b;
      if( c<0 || c>b ) continue;
      const int nconstraint = static_cast<int>(a==b) + static_cast<int>(b==c) + static_cast<int>(c==0);
      if( nconstraint==0 ) ndof_expected += 2;
      else if( nconstraint==1 ) ndof_expected += 1;
    }
  }
  int ntype[5] = {0,0,0,0,0};
  for(const int type : lattice.baseTypes) ntype[type]++;
  std::cout << "# L = " << L
            << "  NVertices = " << lattice.NVertices()
            << "  NTriangles = " << dual.NVertices()
            << "  nBasePoints = " << lattice.basePoints.size()
            << "  types(0..4) = " << ntype[0] << " " << ntype[1] << " " << ntype[2] << " " << ntype[3] << " " << ntype[4]
            << std::endl;
  std::cout << "# nparams = " << opt.size() << "  N_DOF (sorted-triple count) = " << ndof_expected << std::endl;
  if( opt.size()!=ndof_expected ){
    std::cout << "# S1 CHECK FAILED: parameter count" << std::endl;
    return 2;
  }

  // (2) initial parameters reproduce a fresh uniform lattice
  RefinedIcosahedron lattice0(L);
  double maxdev = 0.0;
  for(Idx in=0; in<lattice.NVertices(); in++){
    const double d = (lattice.vertices[in]-lattice0.vertices[in]).norm();
    if(d>maxdev) maxdev = d;
  }
  std::cout << "# uniform round trip: max |r - r_uniform| = " << maxdev << std::endl;
  if( maxdev>1.0e-13 ){
    std::cout << "# S1 CHECK FAILED: uniform round trip" << std::endl;
    return 2;
  }
  std::cout << "# S1 checks passed" << std::endl;
  std::cout << "# nprint = " << nprint << "  nrestart_max = " << nrestart_max << std::endl;

  if( opt.size()==0 ){
    std::cout << "# no free parameters at this L (the uniform lattice is the only I_h-symmetric placement)" << std::endl;
    return 0;
  }

  // ---- save the uniform (initial) vertices ----
  {
    const std::string path = "area_opt_symm_vertices_uniform_L"+std::to_string(L)+"_claude.dat";
    std::ofstream os( path, std::ios::out | std::ios::trunc );
    os << std::scientific << std::setprecision(16);
    for(Idx in=0; in<lattice0.NVertices(); in++){
      const V3& r = lattice0.vertices[in];
      os << r[0] << " " << r[1] << " " << r[2] << std::endl;
    }
    os.close();
    std::cout << "# wrote " << path << std::endl;
  }

  const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex2;
  gsl_multimin_fminimizer *s = NULL;
  gsl_vector *ss, *x;
  gsl_multimin_function minex_func;

  size_t iter = 0;
  size_t iter_total = 0;
  int status = GSL_CONTINUE;
  double size = 0.0;

  /* Starting point */
  x = gsl_vector_alloc ( opt.size() );
  for(Idx i=0; i<opt.size(); i++) gsl_vector_set (x, i, opt.p[i]);

  const double f_initial = my_f( x, (void*)&opt );
  const double mean_initial = opt.mean_site_volume;
  std::cout << "# initial: f = " << f_initial
            << "  mean site volume = " << mean_initial
            << "  rel spread = " << f_initial/mean_initial
            << "  sum - 4pi = " << opt.sum_site_volume-4.0*M_PI << std::endl;

  // ---- obtuse stop ----
  // all-acute triangulation: sum of site volumes = 4\pi exactly; an obtuse triangle over-counts.
  gsl_vector *x_acute = gsl_vector_alloc ( opt.size() );
  gsl_vector_memcpy( x_acute, x );
  double f_checked = f_initial;
  double f_acute = f_initial;
  bool failed = false;
  int fail_pass = -1;
  size_t fail_iter = 0;
  double fail_f = 0.0;
  double fail_excess = 0.0;
  const double excess_tol = 1.0e-9 * 4.0*M_PI;

  /* Set initial step sizes */
  ss = gsl_vector_alloc ( opt.size() );
  gsl_vector_set_all (ss, 0.1*lattice.len/L);

  /* Initialize method */
  minex_func.n = opt.size();
  minex_func.f = my_f;
  minex_func.params = &opt;

  s = gsl_multimin_fminimizer_alloc (T, opt.size());

  // ---- Nelder-Mead passes with restarts ----
  double f_prev = f_initial;
  int npass = 0;
  for(int ipass=0; ipass<=nrestart_max; ipass++){
    npass = ipass+1;

    // fresh simplex around the current best point x
    gsl_multimin_fminimizer_set (s, &minex_func, x, ss);
    iter = 0;
    status = GSL_CONTINUE;

    do{
      iter++;
      iter_total++;
      status = gsl_multimin_fminimizer_iterate(s);

      if (status) break;

      // obtuse stop: check the best point whenever it improves
      if( s->fval < f_checked ){
        f_checked = s->fval;
        my_f( s->x, (void*)&opt );
        const double excess = opt.sum_site_volume - 4.0*M_PI;
        if( !std::isfinite(opt.sum_site_volume) || excess > excess_tol ){
          failed = true;
          fail_pass = ipass;
          fail_iter = iter;
          fail_f = s->fval;
          fail_excess = excess;
          const std::string path = "area_opt_symm_vertices_obtuse_L"+std::to_string(L)+"_claude.dat";
          std::ofstream os( path, std::ios::out | std::ios::trunc );
          os << std::scientific << std::setprecision(16);
          for(Idx in=0; in<lattice.NVertices(); in++){
            const V3& r = lattice.vertices[in];
            os << r[0] << " " << r[1] << " " << r[2] << std::endl;
          }
          os.close();
          std::cout << "# wrote " << path << std::endl;
          break;
        }
        gsl_vector_memcpy( x_acute, s->x );
        f_acute = s->fval;
      }

      size = gsl_multimin_fminimizer_size (s);
      status = gsl_multimin_test_size (size, 1e-10);

      if( nprint>0 && iter%nprint==0 ){
        printf ("pass %3d iter %12zu total %12zu f() = %.15e size = %.6e\n",
                ipass, iter, iter_total, s->fval, size);
      }
    } while (status == GSL_CONTINUE && iter < 100000*static_cast<size_t>(L*L));

    const double f_pass = s->fval;
    printf ("# pass %3d end: iter = %zu  f = %.15e  size = %.6e  status = %d (%s)  nonfinite evals so far = %ld\n",
            ipass, iter, f_pass, size, status, gsl_strerror(status), n_nonfinite);

    if( failed ){
      printf ("# FAILURE: obtuse configuration reached at pass %d iter %zu: f = %.15e  sum(site_volumes) - 4pi = %.6e\n",
              fail_pass, fail_iter, fail_f, fail_excess);
      printf ("# stopping; the result is the last all-acute best point (f = %.15e)\n", f_acute);
      break;
    }

    if( !std::isfinite(f_pass) ){
      printf ("# pass %3d: best value non-finite, keeping the previous point and stopping\n", ipass);
      break;
    }

    // continue from the best point of this pass
    gsl_vector_memcpy( x, s->x );

    const bool no_gain = ( f_prev - f_pass <= 1.0e-12 * f_prev );
    f_prev = f_pass;
    if( ipass>0 && no_gain ) break;
  }

  // ---- load the last all-acute best point and summarize ----
  const double f_final = my_f( x_acute, (void*)&opt );
  const double mean_final = opt.mean_site_volume;

  std::cout << "# passes = " << npass << "  total iterations = " << iter_total
            << "  nonfinite cost evaluations = " << n_nonfinite << std::endl;
  std::cout << "# final: f = " << f_final
            << "  mean site volume = " << mean_final
            << "  rel spread = " << f_final/mean_final << std::endl;
  std::cout << "# final: sum of site volumes = " << opt.sum_site_volume
            << "  4pi = " << 4.0*M_PI
            << "  diff = " << opt.sum_site_volume-4.0*M_PI << std::endl;
  std::cout << "# reduction f_final/f_initial = " << f_final/f_initial << std::endl;
  if( failed ){
    std::cout << "# RESULT: FAILURE (obtuse configuration reached at pass " << fail_pass
              << ", iter " << fail_iter << "); vertices below = last all-acute best point" << std::endl;
  }
  else{
    std::cout << "# RESULT: no obtuse configuration reached" << std::endl;
  }

  // ---- save the best vertices and parameters ----
  {
    const std::string path = "area_opt_symm_vertices_L"+std::to_string(L)+"_claude.dat";
    std::ofstream os( path, std::ios::out | std::ios::trunc );
    os << std::scientific << std::setprecision(16);
    for(Idx in=0; in<lattice.NVertices(); in++){
      const V3& r = lattice.vertices[in];
      os << r[0] << " " << r[1] << " " << r[2] << std::endl;
    }
    os.close();
    std::cout << "# wrote " << path << std::endl;
  }
  {
    const std::string path = "area_opt_symm_params_L"+std::to_string(L)+"_claude.dat";
    std::ofstream os( path, std::ios::out | std::ios::trunc );
    os << std::scientific << std::setprecision(16);
    os << "# base-point-index vertex-index type params..." << std::endl;
    for(Idx iff=0; iff<static_cast<Idx>(lattice.basePoints.size()); iff++){
      const int type = lattice.baseTypes[iff];
      os << iff << " " << lattice.basePoints[iff] << " " << type;
      if(type==1 || type==2 || type==3) os << " " << opt.p[ opt.if2pIdx.at(iff) ];
      if(type==4) os << " " << opt.p[ opt.if2pIdx.at(iff) ] << " " << opt.p[ opt.if2pIdx.at(iff)+1 ];
      os << std::endl;
    }
    os.close();
    std::cout << "# wrote " << path << std::endl;
  }

  gsl_vector_free(x);
  gsl_vector_free(x_acute);
  gsl_vector_free(ss);
  gsl_multimin_fminimizer_free (s);

  if( failed ) return 3;
  return status;
}
