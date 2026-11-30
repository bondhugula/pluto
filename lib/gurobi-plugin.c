/*
 * Pluto: An automatic parallelizer and locality optimizer
 *
 * Author: Aravind Acharya
 *
 * This software is available under the MIT license. Please see LICENSE in the
 * top-level directory for details.
 *
 * This file is part of libpluto.
 *
 */

#ifdef GUROBI
#include <assert.h>
#include <gurobi_c.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include "constraints.h"
#include "pluto/matrix.h"
#include "pluto/pluto.h"
#include "pluto/pluto_internal.h"
#include <assert.h>
#include <gurobi_c.h>
#include <math.h>

/* The file provides an interface to solve Pluto's constraints with Gurobi as
 * the (I)LP solver. The file contains routines that create an (I)LP problem
 * from Pluto's constraint matrix. The objective for the optimization problem
 * is given as a PlutoMatrix. The constraints are solved and a non-null solution
 * is returned if a solution exists. The choice of solving ILP/LP can be
 * given as a command line option to polycc.  */

/// Prints the error message corresponding to the error value passed.
static inline void check_error_gurobi(GRBmodel *lp, int error) {
  if (error) {
    GRBenv *env;
    env = GRBgetenv(lp);
    printf("ERROR: %s\n", GRBgeterrormsg(env));
    exit(1);
  }
}

/// Creates a double array for the Gurobi objective from the objective matrix.
/// The input PlutoMatrix should have a single row and the column elements
/// correspond to the coefficients of the variables in the objective function.
static double *get_gurobi_objective_from_pluto_matrix(PlutoMatrix *obj) {
  assert(obj->nrows == 1);
  double *grb_obj = (double *)malloc(sizeof(double) * (obj->ncols));
  for (unsigned j = 0; j < obj->ncols; j++) {
    grb_obj[j] = (double)(obj->val[0][j]);
  }
  return grb_obj;
}

/// Constructs constraints for the Gurobi problem from pluto_constraints.
/// Assumes that there are no rows or cols in the input model lp.
static void
set_gurobi_constraints_from_pluto_constraints(GRBmodel *lp,
                                              const PlutoConstraints *cst) {
  unsigned nrows = cst->nrows;
  unsigned ncols = cst->ncols - 1;

  int *index = (int *)malloc((ncols) * sizeof(int));
  double *value = (double *)malloc((ncols) * sizeof(double));

  /* Populate the constraints row by row. */
  for (unsigned i = 0; i < nrows; i++) {
    unsigned k = 0;
    for (unsigned j = 0; j < ncols; j++) {
      if (cst->val[i][j] != 0) {
        index[k] = j;
        value[k] = (double)cst->val[i][j];
        k++;
      }
    }
    double rhs = (double)-(cst->val[i][ncols]);
    /* Trivial constraint. Therefore this can be skipped. */
    if (k == 0) {
      continue;
    }
    if (cst->is_eq[i]) {
      /* For equality constraints the bounds are fixed. */
      GRBaddconstr(lp, k, index, value, GRB_EQUAL, rhs, NULL);
    } else {
      /* Add a lower bound on each row of the inequality. */
      GRBaddconstr(lp, k, index, value, GRB_GREATER_EQUAL, rhs, NULL);
    }
  }
  free(index);
  free(value);
}

/// Retrieves the integer solution from the input gurobi problem.
/// Assumes that the optimal solution exists and has been found.
static int64_t *get_ilp_solution_from_gurobi_problem(GRBmodel *lp,
                                                     PlutoContext *context) {
  int num_cols;

  int error = GRBgetintattr(lp, GRB_INT_ATTR_NUMVARS, &num_cols);
  check_error_gurobi(lp, error);

  int64_t *sol = (int64_t *)malloc(num_cols * sizeof(int64_t));

  for (int i = 0; i < num_cols; i++) {
    double x;
    int error = GRBgetdblattrelement(lp, GRB_DBL_ATTR_X, i, &x);
    check_error_gurobi(lp, error);
    PLUTO_DEBUG(printf("c%d = %ld, ", i, (int64_t)round(x)););
    sol[i] = (int64_t)round(x);
  }
  return sol;
}

/// Retrieves the rational solution from the input gurobi problem.
/// Assumes that the optimal solution exists and has been found.
static double *get_lp_solution_from_gurobi_problem(GRBmodel *lp,
                                                   PlutoContext *context) {
  int num_cols;

  int error = GRBgetintattr(lp, GRB_INT_ATTR_NUMVARS, &num_cols);
  check_error_gurobi(lp, error);

  double *sol = (double *)malloc(num_cols * sizeof(double));

  GRBgetdblattrarray(lp, GRB_DBL_ATTR_X, 0, num_cols, sol);

  if (context->options->debug) {
    for (int i = 0; i < num_cols; i++) {
      printf("c_%d=%0.6f,", i, sol[i]);
    }
    printf("\n");
  }

  return sol;
}

static inline void find_optimal_solution_gurobi(GRBmodel *lp, double tol) {
  GRBsetdblparam(GRBgetenv(lp), "IntFeasTol", tol);

  GRBoptimize(lp);
}

/// Solve the gurobi problem lp. If an optimal solution is found, then it
/// returns false. The caller can retrieve the solution from the gurobi model
/// object lp. If the problem is infeasible, the routine returns true. If the
/// problem is unbounded, the program terminates with the corresponding error
/// message.
static bool pluto_constraints_solve_gurobi(GRBmodel *lp, double tol,
                                           PlutoContext *context) {
  find_optimal_solution_gurobi(lp, tol);

  int optim_status;
  GRBgetintattr(lp, GRB_INT_ATTR_STATUS, &optim_status);

  if (optim_status == GRB_INFEASIBLE) {
    return 1;
  }

  if (optim_status == GRB_UNBOUNDED) {
    printf("[Pluto]: Unbounded model. This appears to be a problem in Pluto's "
           "ILP/LP construction. Aborting\n");
    exit(1);
  }

  /* The model is proven either to be infeasible or unbounded. Return as unsat
   * in such cases. For debugging purposes, one can set DualReductions
   * to 0 for a conclusive result. Both of these are actually undesirable in
   * our case. */
  if (optim_status == GRB_INF_OR_UNBD) {
    return 1;
  }

  double objval;
  GRBgetdblattr(lp, GRB_DBL_ATTR_OBJVAL, &objval);
  PLUTO_DEBUG(printf("Objective value: %0.6f\n", objval););

  return 0;
}

/// Returns the objective array for scaling MIP. The objective is to reduce the
/// sum of the scaling factors of each connected component.
static double *get_gurobi_scaling_obj(int num_ccs,
                                      unsigned num_sols_to_be_scaled) {
  int nvars = num_sols_to_be_scaled + num_ccs;
  double *obj = (double *)malloc(nvars * sizeof(double));
  for (int i = 0; i < num_ccs; i++) {
    obj[i] = 1.0f;
  }
  for (int i = num_ccs; i < nvars; i++) {
    obj[i] = 0.0f;
  }
  return obj;
}

/// Sets the lower bound of the first lb1 variables to 1 and the next lb0
/// variables to zero.
static double *get_lower_bounds_for_variables(int lb1, int lb0) {
  double *lb = (double *)malloc((lb0 + lb1) * sizeof(double));

  /* Elements with lower bound one. */
  for (int i = 0; i < lb1; i++) {
    lb[i] = 1.0f;
  }

  /* Elements with lower bound zero. */
  for (int i = lb1; i < lb1 + lb0; i++) {
    lb[i] = 0.0f;
  }
  return lb;
}

/// Solves scaling MIP with an integer tolerance of 0.01.
static double *pluto_mip_scale_solutions_gurobi(GRBmodel *lp,
                                                PlutoContext *context) {
  bool is_unsat = pluto_constraints_solve_gurobi(lp, 1e-2, context);
  if (is_unsat) {
    printf("[Pluto]: Error in scaling MIP, Aborting.\n");
    exit(1);
  }

  double *scale_sols = get_lp_solution_from_gurobi_problem(lp, context);
  return scale_sols;
}

/// Constructs a gurobi model for scaling MIP. Assumes that the CSR matrices are
/// indexed from 1 instead of 0.
static GRBmodel *get_scaling_lp_gurobi(double *fpsol, unsigned num_sols,
                                       double **val, int **index, unsigned npar,
                                       int num_ccs, GRBenv *env) {
  GRBmodel *lp = NULL;

  int num_sols_to_be_scaled = num_sols - npar - 1;

  char *vtype = (char *)malloc(num_sols_to_be_scaled + num_ccs);
  for (int i = 0; i < num_ccs; i++) {
    vtype[i] = GRB_CONTINUOUS;
  }
  for (int i = num_ccs; i < num_ccs + num_sols_to_be_scaled; i++) {
    vtype[i] = GRB_INTEGER;
  }

  double *grb_obj = get_gurobi_scaling_obj(num_ccs, num_sols_to_be_scaled);

  double *lb = get_lower_bounds_for_variables(num_ccs, num_sols_to_be_scaled);

  /* Gurobi makes a copy of the arrays */
  GRBnewmodel(env, &lp, NULL, num_ccs + num_sols_to_be_scaled, grb_obj, lb,
              NULL, vtype, NULL);
  free(grb_obj);
  free(lb);
  free(vtype);

  for (unsigned i = npar + 1; i < num_sols; i++) {
    int col_num = i - npar - 1 + num_ccs;
    if (fabs(fpsol[i]) > 1e-7) {
      val[i - npar - 1][1] = fpsol[i];

      /* This is specific to gurobi as it assumes that the constraint matrix is
       * indexed from 0 (as opposed to 1 in glpk). */
      index[i - npar - 1][1]--;
      index[i - npar - 1][2]--;
      int error = GRBaddconstr(lp, 2, &(index[i - npar - 1][1]),
                               &(val[i - npar - 1][1]), GRB_EQUAL, 0.0, NULL);
      if (error) {
        printf("ERROR: %s\n", GRBgeterrormsg(env));
        exit(1);
      }
      GRBsetdblattrelement(lp, GRB_DBL_ATTR_LB, col_num, 1.0);
    } else {
      /* Set the lower and upper bounds of the variable to zero. */
      GRBsetdblattrelement(lp, GRB_DBL_ATTR_UB, col_num, 0.0);
    }
  }

  return lp;
}

/// The rational solutions of pluto-lp are scaled on a per connected component
/// basis. The following routine returns the maximum scaling factor among the
/// scaling factors of each connected component; the largest among the first
/// num_ccs elements of the array sol.
static int64_t get_max_scale_factor(double *sol, int num_ccs) {
  int64_t max = 0;

  for (int i = 0; i < num_ccs; i++) {
    if (sol[i] > max) {
      max = (int64_t)round(sol[i]);
    }
  }
  return max;
}

/// Finds the lexmin solution for the constraints using Gurobi. It returns an
/// integer solution if the constraints are feasible and the ILP problem is
/// bounded; else it returns null.
int64_t *pluto_prog_constraints_lexmin_gurobi(const PlutoConstraints *cst,
                                              PlutoMatrix *obj, double **val,
                                              int **index, unsigned npar,
                                              int num_ccs) {
  unsigned num_vars = cst->ncols - 1;

  GRBenv *env = NULL;
  GRBmodel *lp = NULL;

  PlutoContext *context = cst->context;
  PlutoOptions *options = context->options;

  PLUTO_DEBUG(
      printf("[pluto] pluto_prog_constraints_lexmin_gurobi (%d variables, "
             "%d constraints)\n",
             cst->ncols - 1, cst->nrows););
  GRBloadenv(&env, NULL);
  GRBsetintparam(env, GRB_INT_PAR_OUTPUTFLAG, 0);

  double *grb_obj = get_gurobi_objective_from_pluto_matrix(obj);

  /* Default type is GRB_CONTINUOUS - that is, reals. */
  char *vtype = NULL;

  /* Set integer constraints on all variables of the ILP. */
  if (!options->lp) {
    vtype = (char *)malloc(sizeof(char) * num_vars);
    for (unsigned i = 0; i < num_vars; i++) {
      vtype[i] = GRB_INTEGER;
    }
  }

  /* Create gurobi model. Add objective and variable types during creation of
   * the object itself. By default all variables have a lower bound of 0. */
  GRBnewmodel(env, &lp, NULL, num_vars, grb_obj, NULL, NULL, vtype, NULL);
  free(grb_obj);
  free(vtype);

  /* Set objective direction to minimization. */
  GRBsetintattr(lp, GRB_INT_ATTR_MODELSENSE, GRB_MINIMIZE);

  set_gurobi_constraints_from_pluto_constraints(lp, cst);

  if (options->debug) {
    GRBwrite(lp, "pluto.lp");
  }

  bool is_unsat = pluto_constraints_solve_gurobi(lp, 1e-7, context);

  if (is_unsat) {
    GRBfreemodel(lp);
    GRBfreeenv(env);
    return NULL;
  }

  int64_t *sol;
  if (options->lp) {
    double *fpsol = get_lp_solution_from_gurobi_problem(lp, context);
    unsigned num_sols = num_vars;
    GRBfreemodel(lp);

    lp = get_scaling_lp_gurobi(fpsol, num_sols, val, index, npar, num_ccs, env);

    if (options->debug) {
      GRBwrite(lp, "pluto-scaling-mip.lp");
    }

    double *scale_sols = pluto_mip_scale_solutions_gurobi(lp, context);

    int64_t max_scale_factor = get_max_scale_factor(scale_sols, num_ccs);

    sol = (int64_t *)malloc(sizeof(int64_t) * num_sols);
    for (unsigned i = 0; i < npar + 1; i++) {
      sol[i] = max_scale_factor * (int64_t)round(fpsol[i]);
    }

    int col_iter = num_ccs;

    for (unsigned i = npar + 1; i < cst->ncols - 1; i++) {
      double x = scale_sols[col_iter++];
      PLUTO_DEBUG(printf("c%d = %ld, ", i, (int64_t)round(x)););
      sol[i] = (int64_t)round(x);
    }

    PLUTO_DEBUG(printf("\n"););
    free(fpsol);
    free(scale_sols);
  } else {
    sol = get_ilp_solution_from_gurobi_problem(lp, context);
  }

  GRBfreemodel(lp);
  GRBfreeenv(env);

  return sol;
}

/// The routine is called during the construction of FCG in pluto-lp-dfp. It
/// returns a rational solution if the optimal solution exists; else it returns
/// NULL.
double *pluto_fcg_constraints_lexmin_gurobi(const PlutoConstraints *cst,
                                            PlutoMatrix *obj) {
  GRBenv *env = NULL;
  GRBmodel *lp = NULL;
  GRBloadenv(&env, NULL);
  GRBsetintparam(env, GRB_INT_PAR_OUTPUTFLAG, 0);

  PlutoContext *context = cst->context;
  PlutoOptions *options = context->options;

  unsigned num_vars = cst->ncols - 1;

  double *grb_obj = get_gurobi_objective_from_pluto_matrix(obj);

  char *vtype = NULL;

  /* Set integer constraints on all variables of the ILP. */
  if (!options->lp) {
    vtype = (char *)malloc(sizeof(char) * num_vars);
    for (unsigned i = 0; i < num_vars; i++) {
      vtype[i] = GRB_INTEGER;
    }
  }

  /* Create gurobi model. Add objective and variable types during creation of
   * the object itself. */
  GRBnewmodel(env, &lp, NULL, num_vars, grb_obj, NULL, NULL, vtype, NULL);
  free(grb_obj);
  free(vtype);

  set_gurobi_constraints_from_pluto_constraints(lp, cst);

  if (options->debug) {
    GRBwrite(lp, "pluto-pairwise-constraints-gurobi.lp");
  }

  bool is_unsat = pluto_constraints_solve_gurobi(lp, 1e-7, context);

  double *sol = NULL;
  if (!is_unsat)
    sol = get_lp_solution_from_gurobi_problem(lp, context);

  GRBfreemodel(lp);
  GRBfreeenv(env);

  return sol;
}
#endif
