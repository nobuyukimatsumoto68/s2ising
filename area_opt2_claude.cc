// https://www.gnu.org/software/gsl/doc/html/multimin.html#c.gsl_multimin_fminimizer_type
//
// M1 copy of area_opt2.cc (see s2ising_primal_opt_impl_plan_claude.md, "Minimal path").
// Optimizer and cost are the user's, unchanged: optimizer.h OptimizerBase / AreaCostEvaluator
// (all vertices free in (\theta,\phi); cost = std of dual.site_volumes).
// Changes w.r.t. area_opt2.cc (old lines kept commented):
//   - L from -DLL (default 2)
//   - print every nprint-th iteration only (argv[1], default 1000)
//   - Nelder-Mead restarts: after a pass converges (simplex size < 1e-8) or hits the per-pass
//     iteration cap, rebuild a fresh simplex around the best point and continue, until a pass
//     lowers f by less than a relative 1e-12, or nrestart_max passes (argv[2], default 20).
//     Remedy for Nelder-Mead stagnation: C. T. Kelley, SIAM J. Optim. 10 (1999) 43.
//   - save the uniform (initial) vertices and the best vertices as "x y z" per line
//   - print a summary: initial / final cost, relative spread, and the sum of site volumes vs 4\pi
//     (sum > 4\pi signals obtuse triangles, where site_volumes over-counts)
//   - obtuse stop (added after M1 run 2, where restarts drove the run into obtuse triangles and the
//     cost was exploited): whenever the best point improves, check sum(site_volumes) vs 4\pi; at the
//     first obtuse (or non-finite) best point, save it to area_opt_vertices_obtuse_L<L>_claude.dat,
//     stop all passes, report FAILURE, and return the last all-acute best point (exit code 3)
// Nelder-Mead simplex (GSL nmsimplex2): J. A. Nelder and R. Mead, Comput. J. 7 (1965) 308.
//
// Usage: ./area_opt2_claude.o [nprint] [nrestart_max]

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <cstdio>
#include <complex>

// #include <hdf5.h>
// #include "highfive/H5File.hpp"
// #include <highfive/H5File.hpp>
// #include <highfive/H5DataSet.hpp>
// #include <highfive/H5DataSpace.hpp>

#include <algorithm>
#include <filesystem>
#include <string>
#include <cstdlib>
#include <cmath>


#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>


using Idx=std::size_t;
using V3 = Eigen::Vector3d;
using V2 = Eigen::Vector2d;
using M3 = Eigen::Matrix3d;
using Complex = std::complex<double>;

#include "icosahedron.h"
#include "lattices.h"
#include "sphere.h"
#include "optimizer.h"


#include <gsl/gsl_errno.h>
#include <gsl/gsl_multimin.h>


#ifndef LL
#define LL 2
#endif


// number of cost evaluations that returned a non-finite value (NaN from sphericalarea when a
// circumcenter sub-triangle degenerates, i.e. a triangle is at/over a right angle)
static long n_nonfinite = 0;

double my_f (const gsl_vector *v, void *params){
  // double x, y;
  AreaCostEvaluator *opt = (AreaCostEvaluator *)params;

  for(Idx i=0; i<opt->size(); i++) {
    opt->yns[i] = gsl_vector_get(v, i);
  }

  // return opt->cost();
  const double f = opt->cost();
  if( !std::isfinite(f) ) n_nonfinite++;
  return f;
}



int main(int argc, char* argv[]){

  // const int L = 2;
  const int L = LL;

  // return GSL errors as status codes instead of aborting (M1 run 1: "contraction failed" from a
  // non-finite cost aborted the program before the vertices were saved)
  gsl_set_error_handler_off();

  int nprint = 1000;
  if(argc>=2) nprint = std::atoi(argv[1]);

  int nrestart_max = 20;
  if(argc>=3) nrestart_max = std::atoi(argv[2]);

  RefinedIcosahedron lattice(L);
  RefinedIcosahedronDual dual(lattice);
  AreaCostEvaluator opt(dual);

  std::cout << std::scientific << std::setprecision(16);
  std::cout << "# L = " << L
            << "  NVertices = " << lattice.NVertices()
            << "  NTriangles = " << dual.NVertices()
            << "  nparams = " << opt.size()
            << "  nprint = " << nprint
            << "  nrestart_max = " << nrestart_max << std::endl;

  // ---- save the uniform (initial) vertices ----
  {
    const std::string path = "area_opt_vertices_uniform_L"+std::to_string(L)+"_claude.dat";
    std::ofstream os( path, std::ios::out | std::ios::trunc );
    os << std::scientific << std::setprecision(16);
    for(Idx in=0; in<lattice.NVertices(); in++){
      const V3& r = lattice.vertices[in];
      os << r[0] << " " << r[1] << " " << r[2] << std::endl;
    }
    os.close();
    std::cout << "# wrote " << path << std::endl;
  }

  // double par[5] = {1.0, 2.0, 10.0, 20.0, 30.0};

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

  for(Idx i=0; i<opt.size(); i++) gsl_vector_set (x, i, opt.yns[i]);

  const double f_initial = my_f( x, (void*)&opt );
  const double mean_initial = dual.mean_site_volume;
  std::cout << "# initial: f = " << f_initial
            << "  mean site volume = " << mean_initial
            << "  rel spread = " << f_initial/mean_initial << std::endl;

  // ---- obtuse stop (M1 run 2) ----
  // site_volumes is the triangle area only while every triangle is acute: then
  // sum_f site_volumes = 4\pi exactly. An obtuse triangle puts its circumcenter outside, the
  // unsigned sub-triangles over-count, and the sum exceeds 4\pi. The cost is meaningless there,
  // so the run stops at the first obtuse (or non-finite) best point and reports a failure.
  // x_acute = last best point verified all-acute (the uniform start is all-acute).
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
        double sum_check = 0.0;
        for(Idx if1=0; if1<dual.NVertices(); if1++) sum_check += dual.site_volumes[if1];
        const double excess = sum_check - 4.0*M_PI;
        if( !std::isfinite(sum_check) || excess > excess_tol ){
          failed = true;
          fail_pass = ipass;
          fail_iter = iter;
          fail_f = s->fval;
          fail_excess = excess;
          // save the first obtuse configuration for inspection (lattice.vertices = s->x now)
          const std::string path = "area_opt_vertices_obtuse_L"+std::to_string(L)+"_claude.dat";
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
      status = gsl_multimin_test_size (size, 1e-8);

      // if (status == GSL_SUCCESS) printf ("converged to minimum at\n");

      // printf ("%15d %10.15e f() = %7.15f size = %.15f\n",
      //         iter,
      //         gsl_vector_get (s->x, 0),
      //         s->fval, size);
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

  // ---- load the best point back and summarize ----
  // const double f_final = my_f( x, (void*)&opt );
  // result = last best point verified all-acute (equals x when no failure occurred)
  const double f_final = my_f( x_acute, (void*)&opt );
  const double mean_final = dual.mean_site_volume;
  double sum_vol = 0.0;
  for(Idx if1=0; if1<dual.NVertices(); if1++) sum_vol += dual.site_volumes[if1];

  std::cout << "# passes = " << npass << "  total iterations = " << iter_total
            << "  nonfinite cost evaluations = " << n_nonfinite << std::endl;
  std::cout << "# final: f = " << f_final
            << "  mean site volume = " << mean_final
            << "  rel spread = " << f_final/mean_final << std::endl;
  std::cout << "# final: sum of site volumes = " << sum_vol
            << "  4pi = " << 4.0*M_PI
            << "  diff = " << sum_vol-4.0*M_PI << std::endl;
  std::cout << "# reduction f_final/f_initial = " << f_final/f_initial << std::endl;
  if( failed ){
    std::cout << "# RESULT: FAILURE (obtuse configuration reached at pass " << fail_pass
              << ", iter " << fail_iter << "); vertices below = last all-acute best point" << std::endl;
  }
  else{
    std::cout << "# RESULT: no obtuse configuration reached" << std::endl;
  }

  // ---- save the best vertices ----
  {
    const std::string path = "area_opt_vertices_L"+std::to_string(L)+"_claude.dat";
    std::ofstream os( path, std::ios::out | std::ios::trunc );
    os << std::scientific << std::setprecision(16);
    for(Idx in=0; in<lattice.NVertices(); in++){
      const V3& r = lattice.vertices[in];
      os << r[0] << " " << r[1] << " " << r[2] << std::endl;
    }
    os.close();
    std::cout << "# wrote " << path << std::endl;
  }

  gsl_vector_free(x);
  gsl_vector_free(x_acute);
  gsl_vector_free(ss);
  gsl_multimin_fminimizer_free (s);

  // return status;
  // exit code: 3 = obtuse failure, otherwise the GSL status of the last pass
  if( failed ) return 3;
  return status;
}
