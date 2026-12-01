// https://www.gnu.org/software/gsl/doc/html/multimin.html#c.gsl_multimin_fminimizer_type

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


/* Paraboloid centered on (p[0],p[1]), with
   scale factors (p[2],p[3]) and minimum p[4] */

double my_f (const gsl_vector *v, void *params){
  double x, y;
  AreaCostEvaluator *opt = (AreaCostEvaluator *)params;
  // double *p = (double *)params;

  // x = gsl_vector_get(v, 0);
  // y = gsl_vector_get(v, 1);

  for(Idx i=0; i<opt->size(); i++) {
    opt->yns[i] = gsl_vector_get(v, i);
    // std::cout << "debug. i = " << i << " " << opt->yns[i] << std::endl;
  }

  return opt->cost();
  // return x*x;
  // return p[2] * (x - p[0]) * (x - p[0]) + p[3] * (y - p[1]) * (y - p[1]) + p[4];
}



int main(void){

  const int L = 2;
  // const int L = 16;
  // const int L = 32;
  // const int L = 48;
  RefinedIcosahedron lattice(L);
  RefinedIcosahedronDual dual(lattice);
  AreaCostEvaluator opt(dual);
  // opt.yns[0] += 0.1;


  double par[5] = {1.0, 2.0, 10.0, 20.0, 30.0};

  const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex2;
  gsl_multimin_fminimizer *s = NULL;
  gsl_vector *ss, *x;
  gsl_multimin_function minex_func;

  size_t iter = 0;
  int status;
  double size;

  /* Starting point */
  x = gsl_vector_alloc ( opt.size() );

  for(Idx i=0; i<opt.size(); i++) gsl_vector_set (x, i, opt.yns[i]);
  // gsl_vector_set (x, 0, 5.0);
  // gsl_vector_set (x, 1, 7.0);

  /* Set initial step sizes to 1 */
  ss = gsl_vector_alloc ( opt.size() );
  // gsl_vector_set_all (ss, 1.0);
  gsl_vector_set_all (ss, 0.1*lattice.len/L);

  /* Initialize method and iterate */
  minex_func.n = opt.size();
  minex_func.f = my_f;
  // minex_func.params = par;
  minex_func.params = &opt;

  s = gsl_multimin_fminimizer_alloc (T, opt.size());
  gsl_multimin_fminimizer_set (s, &minex_func, x, ss);

  do{
    iter++;
    status = gsl_multimin_fminimizer_iterate(s);

    if (status) break;

    size = gsl_multimin_fminimizer_size (s);
    status = gsl_multimin_test_size (size, 1e-8);

    if (status == GSL_SUCCESS) printf ("converged to minimum at\n");

    printf ("%15d %10.15e f() = %7.15f size = %.15f\n",
            iter,
            gsl_vector_get (s->x, 0),
            // gsl_vector_get (s->x, 1),
            s->fval, size);
  } while (status == GSL_CONTINUE && iter < 100000*L*L);

  gsl_vector_free(x);
  gsl_vector_free(ss);
  gsl_multimin_fminimizer_free (s);

  return status;
}
