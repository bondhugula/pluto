/*
 * Pluto: An automatic parallelizer and locality optimizer
 *
 * Copyright (C) 2018-2020 Aravind Acharya
 *
 * This software is available under the MIT license. Please see LICENSE in the
 * top-level directory for details.
 *
 * This file is part of libpluto.
 *
 */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sys/time.h>

#include "constraints.h"
#include "ddg.h"
#include "math_support.h"
#include "pluto/matrix.h"
#include "pluto/pluto.h"
#include "pluto/pluto_internal.h"
#include "pluto/program.h"

#include "isl/constraint.h"
#include "isl/mat.h"
#include "isl/set.h"

#if defined GLPK || defined GUROBI
static int scale_shift_permutations(PlutoProg *prog, int *colour, int c);
static double *pluto_fusion_constraints_feasibility_solve(PlutoConstraints *cst,
                                                          PlutoMatrix *obj);
static bool colour_scc(int scc_id, int *colour, int c, unsigned stmt_pos,
                       int pv, PlutoProg *prog);
static void pluto_print_colours(int *colour, PlutoProg *prog);
static PlutoMatrix *par_preventing_adj_mat = NULL;
static PlutoMatrix *dep_dist_mat = NULL;

static double rtclock() {
  struct timezone Tzp;
  struct timeval Tp;
  int stat;
  stat = gettimeofday(&Tp, &Tzp);
  if (stat != 0)
    printf("Error return from gettimeofday: %d", stat);
  return (Tp.tv_sec + Tp.tv_usec * 1.0e-6);
}

/// Constructs linear independence constraints for each statement in SCC scc_id.
static PlutoConstraints *dfp_get_scc_ortho_constraints(int *colour, int scc_id,
                                                       PlutoProg *prog) {
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  unsigned nstmts = prog->nstmts;
  PlutoConstraints *indcst = NULL;

  Stmt **stmts = prog->stmts;
  unsigned q = 0;

  unsigned coeff_offset = npar + 1;
  bool has_dim_to_be_coloured = false;

  for (unsigned i = 0; i < nstmts; i++) {
    if (stmts[i]->scc_id == scc_id) {
      for (unsigned j = 0; j < stmts[i]->dim_orig; j++) {
        if (colour[q] == 0) {
          if (indcst == NULL) {
            indcst = pluto_constraints_alloc(nstmts, CST_WIDTH, prog->context);
            indcst->nrows = 0;
            indcst->ncols = CST_WIDTH;
          }
          indcst->val[indcst->nrows][coeff_offset + i * (nvar + 1) + j] = 1;
          has_dim_to_be_coloured = true;
        }
        q++;
      }
      if (has_dim_to_be_coloured == true) {
        indcst->val[indcst->nrows][CST_WIDTH - 1] = -1;
        indcst->nrows++;
      }
    } else {
      q += stmts[i]->dim_orig;
    }
    has_dim_to_be_coloured = false;
  }
  return indcst;
}

/// Returns the dependence distance from an lp solution. In case u is non-zero,
/// then each component of u is scaled up by 100 just to indicate a large value.
static int64_t get_dep_dist_from_pluto_sol(double *sol, unsigned npar) {
  int64_t sum = 0;
  for (unsigned i = 0; i < npar; i++) {
    sum = sum + 100 * ceil(sol[i]);
  }
  sum = sum + ceil(sol[npar]);
  return sum;
}

/// A hyperplane is parallel if u+w is zero. Returns true if the lp solution
/// represents a parallel hyperplane.
static inline bool is_lp_solution_parallel(double *sol, unsigned npar) {
  double tmp = 0.0;
  for (unsigned i = 0; i < npar + 1; i++) {
    tmp += sol[i];
  }
  if (tmp == 0.0)
    return true;
  return false;
}

/// A hyperplane is parallel if u+w is zero. Returns true if the integer
/// solution represents a parallel hyperplane.
static inline bool is_ilp_solution_parallel(int64_t *sol, unsigned npar) {
  int64_t tmp = 0;
  for (unsigned i = 0; i < npar + 1; i++) {
    tmp += sol[i];
  }
  if (tmp == 0)
    return true;
  return false;
}

/// Routine to mark parallel SCCs. This is called in the dfp approach to
/// identify parallel SCCs when SCC clustering is disabled.
static void mark_parallel_sccs(int *colour, PlutoProg *prog) {
  PlutoContext *context = prog->context;
  int num_sccs = prog->ddg->num_sccs;

  PlutoConstraints *boundcst = get_coeff_bounding_constraints(prog);
  PlutoMatrix *obj = construct_cplex_objective(boundcst, prog);

  for (int i = 0; i < num_sccs; i++) {
    PLUTO_DEBUG(printf("[pluto] Checking parallelism for SCC %d\n", i););
    double *sol = NULL;
    PlutoConstraints *permutecst = get_scc_permutability_constraints(i, prog);
    PlutoConstraints *indcst = dfp_get_scc_ortho_constraints(colour, i, prog);

    /* If there are no deps or if there are no linear independence
     * constraints then the SCC is parallel */
    if (indcst != NULL) {
      pluto_constraints_add(indcst, boundcst);
      if (permutecst != NULL) {
        pluto_constraints_add(indcst, permutecst);
      }
      sol = pluto_fusion_constraints_feasibility_solve(indcst, obj);

      /* If sol is null, test again with a precise satisfaction check */
      if (sol == NULL) {
        pluto_compute_dep_satisfaction_precise(prog);
        PLUTO_DEBUG(pluto_transformations_pretty_print(prog););
        ddg_update(prog->ddg, prog);
        ddg_compute_scc(prog);
        assert(num_sccs == prog->ddg->num_sccs);
        pluto_constraints_free(permutecst);
        pluto_constraints_free(indcst);
        permutecst = get_scc_permutability_constraints(i, prog);
        indcst = dfp_get_scc_ortho_constraints(colour, i, prog);
        pluto_constraints_add(indcst, boundcst);
        if (permutecst != NULL) {
          pluto_constraints_add(indcst, permutecst);
        }
        sol = pluto_fusion_constraints_feasibility_solve(indcst, obj);
      }
      /* There must exist a hyperplane for an SCC that weakly satisfies
       * all dependences in that SCC */
      assert(sol != NULL);
      if (is_lp_solution_parallel(sol, prog->npar)) {
        prog->ddg->sccs[i].is_parallel = 1;
        PLUTO_DEBUG(printf("SCC %d is parallel \n", i););
      } else {
        prog->ddg->sccs[i].is_parallel = 0;
      }
      pluto_constraints_free(indcst);
    } else {
      /* The case where there are no more dimensions
       * to be found for the SCC */
      prog->ddg->sccs[i].is_parallel = 1;
    }
    free(prog->ddg->sccs[i].sol);
    prog->ddg->sccs[i].sol = sol;
    if (permutecst != NULL) {
      pluto_constraints_free(permutecst);
    }
  }
  pluto_matrix_free(obj);
  pluto_constraints_free(boundcst);
}

/// Print ids and number of parallel SCCs
static void print_parallel_sccs(Graph *ddg) {
  unsigned num_par_sccs = 0;
  printf("Ids Parallel SCCs:");
  for (int i = 0; i < ddg->num_sccs; i++) {
    if (ddg->sccs[i].is_parallel) {
      printf(" %d", i);
      num_par_sccs++;
    }
  }
  printf("\n");
  printf("Number of SCCs:%d\n", ddg->num_sccs);
  printf("Number of Parallel SCCs:%d\n", num_par_sccs);
}

/*************** FCG construction routines *************************/

/// Checks for feasibility of constraints. If feasible, returns the solution;
/// else returns NULL.
static double *pluto_fusion_constraints_feasibility_solve(PlutoConstraints *cst,
                                                          PlutoMatrix *obj) {
  PlutoOptions *options = cst->context->options;
  double *sol = NULL;
  if (options->gurobi) {
#ifdef GUROBI
    sol = pluto_fcg_constraints_lexmin_gurobi(cst, obj);
#endif
  } else {
#ifdef GLPK
    sol = pluto_fcg_constraints_lexmin_glpk(cst, obj);
#endif
  }
  return sol;
}

/// Adds edges in the FCG corresponding to the statements represented by the
/// nodes v1 and v2 in DDG.
static void fcg_add_pairwise_edges(Graph *fcg, unsigned v1, unsigned v2,
                                   PlutoProg *prog, int *colour,
                                   PlutoConstraints *boundcst,
                                   int current_colour,
                                   PlutoConstraints **conflicts,
                                   PlutoMatrix *obj) {
  Graph *ddg = prog->ddg;
  unsigned ndeps = prog->ndeps;
  Dep **deps = prog->deps;
  PlutoContext *context = obj->context;
  PlutoOptions *options = context->options;

  Stmt **stmts = prog->stmts;
  unsigned nstmts = prog->nstmts;
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  Scc *sccs = ddg->sccs;

  bool check_parallel = false;

  assert(*conflicts != NULL);
  PlutoConstraints *conflictcst = *conflicts;

  unsigned row_offset = conflictcst->nrows - CST_WIDTH + 1;

  for (unsigned i = 0; i < ndeps; i++) {
    Dep *dep = deps[i];
    if (dep_is_satisfied(dep)) {
      continue;
    }
    if ((dep->src == v1 && dep->dest == v2) ||
        (dep->src == v2 && dep->dest == v1)) {
      if (dep->cst == NULL) {
        compute_pairwise_permutability(dep, prog);
      }
      PLUTO_DEBUG(printf("Adding Constraints for dependence %d\n", i););
      pluto_constraints_add(conflictcst, dep->cst);
    }
  }

  if (stmts[v1]->intra_stmt_dep_cst != NULL) {
    pluto_constraints_add(conflictcst, stmts[v1]->intra_stmt_dep_cst);
  }

  if (stmts[v2]->intra_stmt_dep_cst != NULL) {
    pluto_constraints_add(conflictcst, stmts[v2]->intra_stmt_dep_cst);
  }

  unsigned src_offset = npar + 1 + (nvar + 1) * v1;
  unsigned dest_offset = npar + 1 + (nvar + 1) * v2;

  unsigned fcg_offset1 = ddg->vertices[v1].fcg_stmt_offset;
  unsigned fcg_offset2 = ddg->vertices[v2].fcg_stmt_offset;

  int src_scc_id = ddg->vertices[v1].scc_id;
  int dest_scc_id = ddg->vertices[v2].scc_id;

  if (options->fuse == kTypedFuse && (src_scc_id != dest_scc_id) &&
      (sccs[src_scc_id].is_parallel || sccs[dest_scc_id].is_parallel)) {
    check_parallel = true;
  } else {
    check_parallel = false;
  }

  /* Solve Pluto LP by setting corresponding coeffs to 0 without any objective.
   * This is the check for fusability of two dimensions */
  for (unsigned i = 0; i < stmts[v1]->dim_orig; i++) {
    /* Note that the vertex should not be coloured. Even if the vertex has a
     * self edge, it must be considered during construction of the FCG. This
     * is because, even after satisfying the permute preventing dep, it might
     * still prevent fusion. */
    if (colour[fcg_offset1 + i] != 0 &&
        colour[fcg_offset1 + i] != current_colour) {
      continue;
    }

    if (fcg->adj->val[fcg_offset1 + i][fcg_offset1 + i] == 1) {
      /* Do not solve LPs if a dimension of a
       * statement is not permutable */
      for (unsigned j = 0; j < stmts[v2]->dim_orig; j++) {
        fcg->adj->val[fcg_offset1 + i][fcg_offset2 + j] = 1;
      }
      continue;
    }

    /* Set the lower bound of the i^th dimension of v1 to 1 */
    conflictcst->val[row_offset + src_offset + i][CST_WIDTH - 1] = -1;
    conflictcst->is_eq[row_offset + src_offset + i] = 0;

    for (unsigned j = 0; j < stmts[v2]->dim_orig; j++) {
      if (colour[fcg_offset2 + j] != 0 &&
          colour[fcg_offset2 + j] != current_colour) {
        continue;
      }
      if (fcg->adj->val[fcg_offset2 + j][fcg_offset2 + j] == 1) {
        fcg->adj->val[fcg_offset1 + i][fcg_offset2 + j] = 1;
        continue;
      }

      /* Set the lower bound of the j^th dimension of v2 to 1 */
      conflictcst->val[row_offset + dest_offset + j][CST_WIDTH - 1] = -1;
      conflictcst->is_eq[row_offset + dest_offset + j] = 0;

      /* Check if fusing the i^th dimension of the source with the j^th
       * dimension of the target is valid */
      prog->num_lp_calls++;
      double tstart = rtclock();
      double *sol =
          pluto_fusion_constraints_feasibility_solve(conflictcst, obj);
      prog->mipTime += rtclock() - tstart;

      /* If no solutions, then dimensions are not fusable.
       * Add an edge in the conflict graph. */
      if (sol == NULL) {
        PLUTO_DEBUG(
            printf("Unable to fuse dimension %d of statement %d", i, v1););
        PLUTO_DEBUG(printf("with dimension %d of statement %d \n", j, v2););
        PLUTO_DEBUG(printf(" Adding edge %d to %d in fcg\n", fcg_offset1 + i,
                           fcg_offset2 + j););
        fcg->adj->val[fcg_offset1 + i][fcg_offset2 + j] = 1;
      } else {
        if (check_parallel && !is_lp_solution_parallel(sol, npar)) {
          /* Add a parallelism preventing edge */
          fcg->adj->val[fcg_offset1 + i][fcg_offset2 + j] = 1;
        }
        free(sol);
      }
      /* Unset the lower bound for the coefficient of c_j.
       * The same constraint matrix is reused for all coeffs. */
      conflictcst->val[row_offset + dest_offset + j][CST_WIDTH - 1] = 0;
      conflictcst->is_eq[row_offset + dest_offset + j] = 1;
    }

    /* Unset the lower bound for the coefficient of c_i.
     * The same constraint matrix is reused for all coeffs. */
    conflictcst->val[row_offset + src_offset + i][CST_WIDTH - 1] = 0;
    conflictcst->is_eq[row_offset + src_offset + i] = 1;
  }
  conflictcst->nrows = row_offset + CST_WIDTH - 1;
  return;
}

/// Returns both intra and inter dependence constraints for dependences between
/// SCC1 and SCC2.
static PlutoConstraints *
get_inter_scc_dep_constraints(int scc1, int scc2, PlutoProg *prog,
                              PlutoConstraints *inter_scc_dep_cst) {
  Dep **deps = prog->deps;
  unsigned ndeps = prog->ndeps;
  Stmt **stmts = prog->stmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  PLUTO_DEBUG_MORE(
      printf("Computing inter-scc dep constraints for SCCs %d and %d\n", scc1,
             scc2););
  for (unsigned i = 0; i < ndeps; i++) {
    Dep *dep = deps[i];
    if (options->rar == 0 && IS_RAR(dep->type)) {
      continue;
    }

    if (dep_is_satisfied(dep)) {
      continue;
    }

    unsigned src_stmt = dep->src;
    unsigned dest_stmt = dep->dest;
    int src_scc = stmts[src_stmt]->scc_id;
    int dest_scc = stmts[dest_stmt]->scc_id;
    if ((src_scc == scc1 || src_scc == scc2) &&
        (dest_scc == scc1 || dest_scc == scc2)) {
      if (dep->cst == NULL) {
        compute_pairwise_permutability(dep, prog);
      }
      if (inter_scc_dep_cst == NULL) {
        unsigned nrows = dep->cst->nrows * ndeps;
        unsigned ncols = dep->cst->ncols;
        inter_scc_dep_cst = pluto_constraints_alloc(nrows, ncols, context);
      }
      pluto_constraints_add(inter_scc_dep_cst, dep->cst);
    }
  }
  return inter_scc_dep_cst;
}

/// Add inter SCC edges in the FCG in the clustered approach where a vertex of
/// the FCG corresponds to a dimension of an SCC.
static void fcg_scc_cluster_add_inter_scc_edges(Graph *fcg, int *colour,
                                                PlutoProg *prog,
                                                PlutoConstraints *conflictcst,
                                                int current_colour,
                                                PlutoMatrix *obj) {
  bool check_parallel = false;
  Graph *ddg = prog->ddg;
  Scc *sccs = ddg->sccs;
  int num_sccs = prog->ddg->num_sccs;
  unsigned nstmts = prog->nstmts;
  unsigned npar = prog->npar;
  unsigned nvar = prog->nvar;
  Stmt **stmts = prog->stmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  PlutoConstraints *inter_scc_cst = NULL;

  for (int scc1 = 0; scc1 < num_sccs; scc1++) {
    unsigned scc1_fcg_offset = sccs[scc1].fcg_scc_offset;
    for (int scc2 = scc1 + 1; scc2 < num_sccs; scc2++) {
      unsigned scc2_fcg_offset = sccs[scc2].fcg_scc_offset;

      if (!ddg_sccs_direct_connected(ddg, prog, scc1, scc2)) {
        continue;
      }

      /* Do not allocate every time for each pair of SCCs. */
      if (!inter_scc_cst)
        inter_scc_cst =
            pluto_constraints_alloc(prog->ndeps * nstmts, CST_WIDTH, context);
      inter_scc_cst->nrows = 0;
      get_inter_scc_dep_constraints(scc1, scc2, prog, inter_scc_cst);
      bool hybridcut = options->hybridcut &&
                       sccs[scc1].has_parallel_hyperplane &&
                       sccs[scc2].has_parallel_hyperplane;
      bool is_stencil = sccs[scc1].is_scc_stencil && sccs[scc2].is_scc_stencil;
      if (!hybridcut && (sccs[scc1].is_parallel || sccs[scc2].is_parallel) &&
          options->fuse == kTypedFuse && !is_stencil) {
        check_parallel = true;
      }

      /* Conflict constraints are added at the end of
       * inter_scc_cst. Hence, we have inter_scc_constraints,
       * followed by bounding constraints, followed by dimension-wise
       * constraints, which are set or unset based on the sccs between which
       * edges have to be added in the fcg */
      unsigned row_offset =
          conflictcst->nrows - CST_WIDTH + 1 + inter_scc_cst->nrows;

      /* Add conflict constraints at the end of inter_scc_constraints */
      pluto_constraints_add(inter_scc_cst, conflictcst);

      /* Set the shifting lb of coefficient for each statement in SCC1 to 0 */
      for (unsigned i = 0; i < sccs[scc1].size; i++) {
        unsigned stmt1 = sccs[scc1].vertices[i];
        unsigned stmt1_offset = npar + 1 + (nvar + 1) * stmt1;
        inter_scc_cst->is_eq[row_offset + stmt1_offset + nvar] = 0;
      }
      /* Set the shifting lb of coefficient for each statement in SCC2 to 0 */
      for (unsigned j = 0; j < sccs[scc2].size; j++) {
        unsigned stmt2 = sccs[scc2].vertices[j];
        unsigned stmt2_offset = npar + 1 + (nvar + 1) * stmt2;
        inter_scc_cst->is_eq[row_offset + stmt2_offset + nvar] = 0;
      }
      /* Check for pairwise permutability of dimensions between scc1 and scc2 */
      for (unsigned dim1 = 0; dim1 < sccs[scc1].max_dim; dim1++) {

        if (colour[scc1_fcg_offset + dim1] != 0 &&
            colour[scc1_fcg_offset + dim1] != current_colour) {
          continue;
        }
        /* If there is a self edge on this vertex, then do not
         * solve LPs. Just add edges to all dimensions of SCC2. */
        if (fcg->adj->val[scc1_fcg_offset + dim1][scc1_fcg_offset + dim1] ==
            1) {
          for (unsigned dim2 = 0; dim2 < sccs[scc2].max_dim; dim2++) {
            fcg->adj->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] = 1;
          }
          continue;
        }
        /* Set lb of dim1 of each statement in Scc 1 */
        for (unsigned i = 0; i < sccs[scc1].size; i++) {
          unsigned stmt1 = sccs[scc1].vertices[i];
          if (dim1 >= stmts[stmt1]->dim_orig) {
            continue;
          }
          unsigned stmt1_offset = npar + 1 + (nvar + 1) * stmt1;
          inter_scc_cst->val[row_offset + stmt1_offset + dim1][CST_WIDTH - 1] =
              -1;
          inter_scc_cst->is_eq[row_offset + stmt1_offset + dim1] = 0;
        }
        for (unsigned dim2 = 0; dim2 < sccs[scc2].max_dim; dim2++) {
          /* Set the lower bounds of dimensions of each statement in SCC2 */
          if (colour[scc2_fcg_offset + dim2] != 0 &&
              colour[scc2_fcg_offset + dim2] != current_colour) {
            continue;
          }
          if (fcg->adj->val[scc2_fcg_offset + dim2][scc2_fcg_offset + dim2] ==
              1) {
            fcg->adj->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] = 1;
            continue;
          }
          for (unsigned j = 0; j < sccs[scc2].size; j++) {
            unsigned stmt2 = sccs[scc2].vertices[j];
            if (dim2 < stmts[stmt2]->dim_orig) {
              unsigned stmt2_offset = npar + 1 + (nvar + 1) * stmt2;
              inter_scc_cst
                  ->val[row_offset + stmt2_offset + dim2][CST_WIDTH - 1] = -1;
              inter_scc_cst->is_eq[row_offset + stmt2_offset + dim2] = 0;
            }
          }

          /* Check if fusing dimension dim1 of the source with dimension dim2
           * of the target is valid */
          prog->num_lp_calls++;
          double tstart = rtclock();
          double *sol =
              pluto_fusion_constraints_feasibility_solve(inter_scc_cst, obj);
          prog->mipTime += rtclock() - tstart;

          /* If no solutions, then dimensions are not fusable.
           * Hence add an edge in the conflict graph. */
          if (sol == NULL) {
            PLUTO_DEBUG(printf("Unable to fuse dim %d of scc %d", dim1, scc1););
            PLUTO_DEBUG(printf(" with dim %d of scc %d \n", dim2, scc2););
            PLUTO_DEBUG(printf(" Adding edge %d to %d in fcg\n",
                               scc1_fcg_offset + dim1,
                               scc2_fcg_offset + dim2););
            fcg->adj->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] = 1;
          } else {
            if (options->lpcolour) {
              dep_dist_mat
                  ->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] =
                  get_dep_dist_from_pluto_sol(sol, npar);
              PLUTO_DEBUG(
                  printf(
                      "Dependence distance between dims %d and %d\n of SCCs %d "
                      "and %d: %ld\n",
                      dim1, dim2, scc1, scc2,
                      dep_dist_mat->val[scc1_fcg_offset + dim1]
                                       [scc2_fcg_offset + dim2]););
            }
            if (check_parallel && !is_lp_solution_parallel(sol, npar)) {
              PLUTO_DEBUG(printf("Adding Parallelism preventing edge"););
              PLUTO_DEBUG(printf("%d to %d in fcg \n", scc1_fcg_offset + dim1,
                                 scc2_fcg_offset + dim2););
              par_preventing_adj_mat
                  ->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] = 1;
            }
            free(sol);
          }
          /* Reset the lower bounds of dimensions of
           * each statement in SCC2 */
          for (unsigned j = 0; j < sccs[scc2].size; j++) {
            unsigned stmt2 = sccs[scc2].vertices[j];
            if (dim2 < stmts[stmt2]->dim_orig) {
              unsigned stmt2_offset = npar + 1 + (nvar + 1) * stmt2;
              inter_scc_cst
                  ->val[row_offset + stmt2_offset + dim2][CST_WIDTH - 1] = 0;
              inter_scc_cst->is_eq[row_offset + stmt2_offset + dim2] = 1;
            }
          }
        }
        /* Reset lb of dim1 of each statement in Scc 1 */
        for (unsigned i = 0; i < sccs[scc1].size; i++) {
          unsigned stmt1 = sccs[scc1].vertices[i];
          if (dim1 < stmts[stmt1]->dim_orig) {
            unsigned stmt1_offset = npar + 1 + (nvar + 1) * stmt1;
            inter_scc_cst
                ->val[row_offset + stmt1_offset + dim1][CST_WIDTH - 1] = 0;
            inter_scc_cst->is_eq[row_offset + stmt1_offset + dim1] = 1;
          }
        }
      }
    }
  }
  pluto_constraints_free(inter_scc_cst);
}

/// Computes intra statement dependence constraints for every unsatisfied
/// dependence
static void compute_intra_stmt_deps(PlutoProg *prog) {
  Dep **deps = prog->deps;
  unsigned ndeps = prog->ndeps;
  Stmt **stmts = prog->stmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  for (unsigned i = 0; i < ndeps; i++) {
    Dep *dep = deps[i];
    if (options->rar == 0 && IS_RAR(dep->type)) {
      continue;
    }

    if (dep_is_satisfied(dep)) {
      continue;
    }

    unsigned src_stmt = dep->src;
    unsigned dest_stmt = dep->dest;
    if (src_stmt == dest_stmt) {
      Stmt *stmt = stmts[src_stmt];
      PLUTO_DEBUG(printf("Computing intra stmt deps stmt: %d\n", src_stmt););
      if (dep->cst == NULL) {
        compute_pairwise_permutability(dep, prog);
      }
      if (stmt->intra_stmt_dep_cst == NULL) {
        unsigned nrows = dep->cst->nrows;
        unsigned ncols = dep->cst->ncols;
        stmt->intra_stmt_dep_cst =
            pluto_constraints_alloc(nrows, ncols, context);
        stmt->intra_stmt_dep_cst->nrows = nrows;
        stmt->intra_stmt_dep_cst->ncols = ncols;
        pluto_constraints_copy(stmt->intra_stmt_dep_cst, dep->cst);
      } else {
        pluto_constraints_add(stmt->intra_stmt_dep_cst, dep->cst);
      }
    }
  }
}

/// Computes dependence constraints for all dependences in the given SCC.
static PlutoConstraints *compute_intra_scc_dep_cst(int scc_id,
                                                   PlutoProg *prog) {
  Dep **deps = prog->deps;
  unsigned ndeps = prog->ndeps;
  Stmt **stmts = prog->stmts;
  PlutoConstraints *intra_scc_dep_cst = NULL;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  PLUTO_DEBUG_MORE(
      printf("Computing intra-scc dep constraints for Scc: %d\n", scc_id););
  for (unsigned i = 0; i < ndeps; i++) {
    Dep *dep = deps[i];
    if (options->rar == 0 && IS_RAR(dep->type)) {
      continue;
    }

    if (dep_is_satisfied(dep)) {
      continue;
    }

    int src_scc = stmts[dep->src]->scc_id;
    int dest_scc = stmts[dep->dest]->scc_id;
    if (src_scc == scc_id && dest_scc == scc_id) {
      if (dep->cst == NULL) {
        compute_pairwise_permutability(dep, prog);
      }
      if (intra_scc_dep_cst == NULL) {
        unsigned nrows = dep->cst->nrows * ndeps;
        unsigned ncols = dep->cst->ncols;
        intra_scc_dep_cst = pluto_constraints_alloc(nrows, ncols, context);
        intra_scc_dep_cst->nrows = 0;
        intra_scc_dep_cst->ncols = dep->cst->ncols;
      }
      pluto_constraints_add(intra_scc_dep_cst, dep->cst);
    }
  }
  return intra_scc_dep_cst;
}

/// Adds permute preventing edges for intra statement dependences. These edges
/// are added as self loops on FCG vertices. These vertices cannot be coloured
/// until the self loops are removed by reconstruction of the FCG. Assumes that
/// there are no loop shifts.
static void add_permute_preventing_edges(Graph *fcg, int *colour,
                                         PlutoProg *prog,
                                         PlutoConstraints *boundcst,
                                         int current_colour, PlutoMatrix *obj) {
  PlutoContext *context = prog->context;
  unsigned nstmts = prog->nstmts;
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  Stmt **stmts = prog->stmts;
  unsigned nrows = boundcst->nrows - CST_WIDTH + 1;

  /* Compute the intra statement dependence constraints */
  compute_intra_stmt_deps(prog);

  unsigned fcg_stmt_offset = 0;
  for (unsigned i = 0; i < nstmts; i++) {
    if (stmts[i]->intra_stmt_dep_cst == NULL) {
      fcg_stmt_offset += stmts[i]->dim_orig;
      continue;
    }
    /* Constraints to check permutability are added in the first row */
    PlutoConstraints *coeff_bounds =
        pluto_constraints_alloc(1, CST_WIDTH, context);
    coeff_bounds->nrows = 0;
    coeff_bounds->ncols = CST_WIDTH;

    /* Add intra statement dependence constraints
     * and bounding constraints */
    PlutoConstraints *intra_stmt_dep_cst = stmts[i]->intra_stmt_dep_cst;
    pluto_constraints_add(coeff_bounds, boundcst);
    pluto_constraints_add(coeff_bounds, intra_stmt_dep_cst);

    unsigned stmt_offset = (npar + 1) + i * (nvar + 1);

    for (unsigned j = 0; j < stmts[i]->dim_orig; j++) {
      if (colour[fcg_stmt_offset + j] != 0 &&
          colour[fcg_stmt_offset + j] != current_colour) {
        continue;
      }
      PLUTO_DEBUG(printf("Checking permutability of dimension %d", j););
      PLUTO_DEBUG(printf(" of statement %d \n", i););
      /* Not an equality constraint. Set the lower bound to 1. */
      coeff_bounds->is_eq[nrows + stmt_offset + j] = 0;
      coeff_bounds->val[nrows + stmt_offset + j][CST_WIDTH - 1] = -1;
      prog->num_lp_calls++;

      double tstart = rtclock();
      double *sol =
          pluto_fusion_constraints_feasibility_solve(coeff_bounds, obj);
      prog->mipTime += rtclock() - tstart;
      /* If the constraints are infeasible then add a self edge in the FCG */

      if (sol == NULL) {
        PLUTO_DEBUG(printf("Dimension %d of stmt %d is not permutable", j, i););
        fcg->adj->val[fcg_stmt_offset + j][fcg_stmt_offset + j] = 1;
      } else {
        free(sol);
      }
      /* reset the coeff bound of this dimension */
      coeff_bounds->is_eq[nrows + stmt_offset + j] = 1;
      coeff_bounds->val[nrows + stmt_offset + j][CST_WIDTH - 1] = 0;
    }
    pluto_constraints_free(coeff_bounds);
    fcg_stmt_offset += stmts[i]->dim_orig;
  }
}

/// Adds permute preventing edges for intra SCC dependences. These edges are
/// added as self loops on FCG vertices. These vertices cannot be coloured
/// until the self loops are removed by reconstruction of the FCG. Assumes that
/// there are no loop shifts.
static void fcg_scc_cluster_add_permute_preventing_edges(
    Graph *fcg, int *colour, PlutoProg *prog, PlutoConstraints *boundcst,
    int current_colour, PlutoMatrix *obj) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  unsigned nstmts = prog->nstmts;
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  Stmt **stmts = prog->stmts;
  int num_sccs = prog->ddg->num_sccs;
  Scc *sccs = prog->ddg->sccs;
  unsigned nrows = boundcst->nrows - CST_WIDTH + 1;

  /* Compute the intra Scc dependence constraints */
  for (int i = 0; i < num_sccs; i++) {
    sccs[i].is_parallel = 1;
    PlutoConstraints *intra_scc_dep_cst = compute_intra_scc_dep_cst(i, prog);

    if (intra_scc_dep_cst != NULL) {
      sccs[i].is_parallel = 0;
      /* Constraints to check permutability are added in the beginning */
      PlutoConstraints *coeff_bounds =
          pluto_constraints_alloc(1, CST_WIDTH, context);
      coeff_bounds->nrows = 0;
      coeff_bounds->ncols = CST_WIDTH;

      pluto_constraints_add(coeff_bounds, boundcst);

      pluto_constraints_add(coeff_bounds, intra_scc_dep_cst);

      unsigned fcg_scc_offset = sccs[i].fcg_scc_offset;
      for (unsigned j = 0; j < sccs[i].max_dim; j++) {
        /* Check for permutability only if the current scc vertex in the
         * fcg is not coloured or has the current colour */
        if (colour[fcg_scc_offset + j] == 0 ||
            colour[fcg_scc_offset + j] == current_colour) {
          PLUTO_DEBUG(
              printf("[Permute_preventing_edges]: Checking permutability "
                     "of dimension %d of Scc %d \n",
                     j, i););
          /* Set the lower bounds of the jth coefficient for all the statements
           * in scc i to 1. */
          for (unsigned k = 0; k < sccs[i].size; k++) {
            unsigned stmt_id = sccs[i].vertices[k];
            if (stmts[stmt_id]->is_orig_loop[j]) {
              unsigned stmt_offset = npar + 1 + stmt_id * (nvar + 1) + j;
              coeff_bounds->is_eq[nrows + stmt_offset] = 0;
              coeff_bounds->val[nrows + stmt_offset][CST_WIDTH - 1] = -1;
            }
          }
          prog->num_lp_calls++;

          double tstart = rtclock();
          double *sol =
              pluto_fusion_constraints_feasibility_solve(coeff_bounds, obj);
          prog->mipTime += rtclock() - tstart;

          /* If the constraints are infeasible then add a self edge in the FCG
           */
          if (sol == NULL) {
            PLUTO_DEBUG(
                printf("Dimension %d of scc %d is not permutable\n", j, i););
            fcg->adj->val[fcg_scc_offset + j][fcg_scc_offset + j] = 1;
          } else {
            if (options->fuse == kTypedFuse) {
              if (!is_lp_solution_parallel(sol, prog->npar)) {
                par_preventing_adj_mat
                    ->val[fcg_scc_offset + j][fcg_scc_offset + j] = 1;

              } else {
                sccs[i].is_parallel = 1;
                PLUTO_DEBUG(
                    printf("Dimension %d of Scc %d is parallel\n", j, i););
              }
            }
            PLUTO_DEBUG(
                printf("Dimension %d of scc %d is permutable\n", j, i););
            free(sol);
          }
          /* reset the coeff bound of this dimension for all statements in the
           * SCC */
          for (unsigned k = 0; k < sccs[i].size; k++) {
            unsigned stmt_id = sccs[i].vertices[k];
            if (j < stmts[stmt_id]->dim_orig) {
              unsigned stmt_offset = npar + 1 + stmt_id * (nvar + 1) + j;
              coeff_bounds->is_eq[nrows + stmt_offset] = 1;
              coeff_bounds->val[nrows + stmt_offset][CST_WIDTH - 1] = 0;
            }
          }
        }
      }
      pluto_constraints_free(coeff_bounds);
    }
    pluto_constraints_free(intra_scc_dep_cst);
  }
}

/// Updates FCG between SCCs in the clustered approach. Edges from any vertex of
/// an SCC with id less than scc2 to an SCC with id greater than or equal to
/// scc2 will be removed. Parallelism preventing edges are removed as well in
/// case of typed fuse
static void update_scc_cluster_fcg_between_sccs(Graph *fcg, int scc1, int scc2,
                                                PlutoProg *prog) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  Graph *ddg = prog->ddg;
  Scc *sccs = ddg->sccs;
  int num_sccs = ddg->num_sccs;
  assert(scc1 != scc2);

  if (options->fuse == kNoFuse) {
    for (int i = 0; i < num_sccs; i++) {
      unsigned scc1_fcg_offset = sccs[i].fcg_scc_offset;
      for (unsigned dim1 = 0; dim1 < sccs[i].max_dim; dim1++) {
        for (int j = 0; j < num_sccs; j++) {
          unsigned scc2_fcg_offset = sccs[j].fcg_scc_offset;
          for (unsigned dim2 = 0; dim2 < sccs[j].max_dim; dim2++) {
            /* No fusion. Hence all sccs are cut. Therefore remove all inter scc
             * edges in FCG */
            if (i != j) {
              fcg->adj->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] = 0;
            }
          }
        }
      }
    }
  } else {
    /* Update fcg only between scc1 and scc2 */
    PLUTO_DEBUG(printf("Updating FCG between SCCs%d and %d\n", scc1, scc2););
    for (int i = 0; i < scc2; i++) {
      unsigned scc1_fcg_offset = sccs[i].fcg_scc_offset;
      for (unsigned dim1 = 0; dim1 < sccs[i].max_dim; dim1++) {
        for (int j = scc2; j < num_sccs; j++) {
          unsigned scc2_fcg_offset = sccs[j].fcg_scc_offset;
          for (unsigned dim2 = 0; dim2 < sccs[j].max_dim; dim2++) {
            fcg->adj->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] = 0;
            fcg->adj->val[scc2_fcg_offset + dim2][scc1_fcg_offset + dim1] = 0;
            if (options->fuse == kTypedFuse) {
              par_preventing_adj_mat
                  ->val[scc1_fcg_offset + dim1][scc2_fcg_offset + dim2] = 0;
              par_preventing_adj_mat
                  ->val[scc2_fcg_offset + dim2][scc1_fcg_offset + dim1] = 0;
            }
          }
        }
      }
    }
  }
}

/// Removes all the edges in the FCG from a dimension of a statement that is in
/// an SCC whose ID is less than scc2 to the dimension of a statement present in
/// an SCC whose ID is greater than or equal to scc2. All inter SCC edges are
/// removed in case of no fuse.
static void update_fcg_between_sccs(Graph *fcg, int scc1, int scc2,
                                    PlutoProg *prog) {
  unsigned nstmts = prog->nstmts;
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  Graph *ddg = prog->ddg;
  Stmt **stmts = prog->stmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  if (!(options->fuse == kTypedFuse)) {
    /* This assertion might not hold in case of typed fuse */
    assert(fcg->to_be_rebuilt == false);
  }
  if (nstmts == 1) {
    return;
  }

  double tstart = rtclock();

  if (options->scc_cluster) {
    update_scc_cluster_fcg_between_sccs(fcg, scc1, scc2, prog);
    prog->fcg_update_time += rtclock() - tstart;
    return;
  }
  /* Assumes that the DDG has already been cut. */
  if (options->fuse == kNoFuse) {
    for (unsigned i = 1; i < nstmts; i++) {
      for (unsigned j = 0; j < i; j++) {
        if (stmts[i]->trans->val[stmts[i]->trans->nrows - 1][nvar + npar] !=
            stmts[j]->trans->val[stmts[j]->trans->nrows - 1][nvar + npar]) {
          unsigned stmt_offset1 = ddg->vertices[i].fcg_stmt_offset;
          unsigned stmt_offset2 = ddg->vertices[j].fcg_stmt_offset;
          for (unsigned k = 0; k < stmts[i]->dim_orig; k++) {
            for (unsigned l = 0; l < stmts[j]->dim_orig; l++) {
              fcg->adj->val[stmt_offset1 + k][stmt_offset2 + l] = 0;
              fcg->adj->val[stmt_offset2 + l][stmt_offset1 + k] = 0;
            }
          }
        }
      }
    }
  } else {
    PLUTO_DEBUG(printf("Updating FCG between SCCs%d and %d\n", scc1, scc2););
    for (unsigned i = 0; i < nstmts; i++) {
      for (unsigned j = 0; j < nstmts; j++) {
        if ((stmts[i]->scc_id >= scc2 && stmts[j]->scc_id < scc2) ||
            (stmts[j]->scc_id >= scc2 && stmts[i]->scc_id < scc2)) {
          unsigned stmt_offset1 = ddg->vertices[i].fcg_stmt_offset;
          unsigned stmt_offset2 = ddg->vertices[j].fcg_stmt_offset;
          for (unsigned k = 0; k < stmts[i]->dim_orig; k++) {
            for (unsigned l = 0; l < stmts[j]->dim_orig; l++) {
              fcg->adj->val[stmt_offset1 + k][stmt_offset2 + l] = 0;
              fcg->adj->val[stmt_offset2 + l][stmt_offset1 + k] = 0;
            }
          }
        }
      }
    }
  }

  prog->fcg_update_time += rtclock() - tstart;
}

/// Adds edges in the FCG between vertices corresponding to the same SCC in the
/// SCC clustered approach.
static void fcg_add_intra_scc_edges(Graph *fcg, PlutoProg *prog) {
  Graph *ddg = prog->ddg;
  int num_sccs = ddg->num_sccs;
  unsigned scc_offset = 0;

  for (int i = 0; i < num_sccs; i++) {
    for (unsigned j = 0; j < ddg->sccs[i].max_dim; j++) {
      for (unsigned k = j + 1; k < ddg->sccs[i].max_dim; k++) {
        fcg->adj->val[scc_offset + j][scc_offset + k] = 1;
        fcg->adj->val[scc_offset + k][scc_offset + j] = 1;
      }
    }
    scc_offset += ddg->sccs[i].max_dim;
  }
  return;
}

/// Checks if the two SCCs are fused till the current level. If yes it returns
/// true else returns false.
static bool are_sccs_fused(PlutoProg *prog, unsigned scc1, unsigned scc2) {
  unsigned num_hyperplanes = prog->num_hyperplanes;
  Scc *sccs = prog->ddg->sccs;
  Stmt **stmts = prog->stmts;
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;

  unsigned stmt1 = sccs[scc1].vertices[0];
  unsigned stmt2 = sccs[scc2].vertices[0];

  bool sccs_fused = true;
  for (unsigned i = 0; i < num_hyperplanes; i++) {
    if (prog->hProps[i].type == H_LOOP) {
      continue;
    }

    int cut_id1 = stmts[stmt1]->trans->val[i][nvar + npar];
    int cut_id2 = stmts[stmt2]->trans->val[i][nvar + npar];

    if (cut_id1 != cut_id2) {
      sccs_fused = false;
      break;
    }
  }
  return sccs_fused;
}

/// Adds fusion conflict edges between all dimensions corresponding to the
/// statements that are not connected in the DDG.
static void add_must_distribute_edges(Graph *fcg, PlutoProg *prog) {
  Graph *transitive_ddg = ddg_create(prog);
  compute_transitive_closure(transitive_ddg);
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  unsigned nstmts = prog->nstmts;
  if (options->scc_cluster) {
    unsigned num_sccs = prog->ddg->num_sccs;
    for (unsigned i = 0; i < num_sccs; i++) {
      for (unsigned j = i + 1; j < num_sccs; j++) {
        /* Check if the two SCCs are connected in the transitive closure. */
        if (ddg_sccs_direct_connected(transitive_ddg, prog, i, j))
          continue;
        /* If the SCCs are already distributed then do not add any 'must
         * distribute' edges. */
        if (!are_sccs_fused(prog, i, j))
          continue;

        unsigned scc_offset1 = prog->ddg->sccs[i].fcg_scc_offset;
        unsigned scc_offset2 = prog->ddg->sccs[j].fcg_scc_offset;
        Scc scc1 = prog->ddg->sccs[i];
        Scc scc2 = prog->ddg->sccs[j];
        for (unsigned dim1 = 0; dim1 < scc1.max_dim; dim1++) {
          for (unsigned dim2 = 0; dim2 < scc2.max_dim; dim2++) {
            fcg->adj->val[scc_offset1 + dim1][scc_offset2 + dim2] = 1;
          }
        }
      }
    }
    graph_free(transitive_ddg);
    return;
  }

  /* When Clustering is turned off. */
  Stmt **stmts = prog->stmts;
  for (unsigned i = 0; i < nstmts; i++) {
    for (unsigned j = i + 1; j < nstmts; j++) {
      if (is_adjacent(transitive_ddg, i, j))
        continue;
      unsigned scc1 = stmts[i]->scc_id;
      unsigned scc2 = stmts[j]->scc_id;
      if (!are_sccs_fused(prog, scc1, scc2))
        continue;
      PLUTO_DEBUG(
          printf("Adding must distribute edges between statements %d and %d\n",
                 i, j););
      unsigned stmt_offset1 = prog->ddg->vertices[i].fcg_stmt_offset;
      unsigned stmt_offset2 = prog->ddg->vertices[j].fcg_stmt_offset;
      for (unsigned dim1 = 0; dim1 < stmts[i]->dim_orig; dim1++) {
        for (unsigned dim2 = 0; dim2 < stmts[j]->dim_orig; dim2++) {
          fcg->adj->val[stmt_offset1 + dim1][stmt_offset2 + dim2] = 1;
        }
      }
    }
  }
  graph_free(transitive_ddg);
}

/// Build the fusion conflict graph for a given program. The current colour is
/// used to rebuild FCG for the current level. This is needed in case we are
/// separating out construction of FCG for permute preventing dependence and
/// fusion preventing dependences only for the vertices that have not been
/// coloured. Vertices that have been coloured with the current colour should
/// also be considered for adding edges in the FCG.
Graph *build_fusion_conflict_graph(PlutoProg *prog, int *colour,
                                   unsigned num_nodes, int current_colour) {
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  unsigned nstmts = prog->nstmts;
  Stmt **stmts = prog->stmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  Graph *ddg = prog->ddg;

  double t_start = rtclock();

  Graph *fcg = graph_alloc(num_nodes, context);

  /* Free those from the previous FCG, if any */
  pluto_matrix_free(par_preventing_adj_mat);
  par_preventing_adj_mat = NULL;
  pluto_matrix_free(dep_dist_mat);
  dep_dist_mat = NULL;

  if (options->fuse == kTypedFuse) {
    par_preventing_adj_mat = pluto_matrix_alloc(num_nodes, num_nodes, context);
    for (unsigned i = 0; i < num_nodes; i++) {
      bzero(par_preventing_adj_mat->val[i], num_nodes * sizeof(int64_t));
    }
  }
  if (options->lpcolour && options->scc_cluster) {
    dep_dist_mat = pluto_matrix_alloc(num_nodes, num_nodes, context);
    for (unsigned i = 0; i < num_nodes; i++) {
      bzero(dep_dist_mat->val[i], num_nodes * sizeof(int64_t));
    }
  }

  PlutoConstraints *boundcst = get_coeff_bounding_constraints(prog);

  PlutoConstraints **conflicts =
      (PlutoConstraints **)malloc(sizeof(PlutoConstraints *));

  /* The last CST_WIDTH-1 rows represent the bounds on the coefficients */
  *conflicts = pluto_constraints_alloc(CST_WIDTH - 1 + boundcst->nrows,
                                       CST_WIDTH, context);
  (*conflicts)->ncols = CST_WIDTH;

  PlutoMatrix *obj = construct_cplex_objective(*conflicts, prog);

  pluto_constraints_add(*conflicts, boundcst);
  assert((*conflicts)->nrows == boundcst->nrows);

  unsigned nrows = boundcst->nrows;
  (*conflicts)->nrows = boundcst->nrows + CST_WIDTH - 1;

  /* u and w are lower bounded by 0 */
  for (unsigned i = 0; i < npar + 1; i++) {
    (*conflicts)->val[nrows + i][i] = 1;
  }

  /* The last CST_WIDTH-(npar+1) rows correspond to equality constraints.
   * These are changed during dimension-wise computation of edges of the FCG.
   * The equality constraints are used to set the transformation coeffs to
   * zero. */
  for (unsigned i = npar + 1; i < CST_WIDTH - 1; i++) {
    (*conflicts)->is_eq[nrows + i] = 1;
    (*conflicts)->val[nrows + i][i] = 1;
  }

  /* Add permutation preventing intra statement dependence edges in the FCG.
   * These are self loops on vertices of the FCG. */
  if (options->scc_cluster) {
    fcg_scc_cluster_add_permute_preventing_edges(fcg, colour, prog, *conflicts,
                                                 current_colour, obj);
  } else {
    add_permute_preventing_edges(fcg, colour, prog, *conflicts, current_colour,
                                 obj);
  }

  /* Add inter statement fusion and permute preventing edges. */
  if (options->fuse == kTypedFuse && !options->scc_cluster) {
    /* The LP solutions are found and the parallel SCCs are marked.
     * However, marking is used only in the parallel case of typed fuse. */
    mark_parallel_sccs(colour, prog);
    PLUTO_DEBUG(print_parallel_sccs(prog->ddg););
  }

  if (options->scc_cluster) {
    fcg_scc_cluster_add_inter_scc_edges(fcg, colour, prog, *conflicts,
                                        current_colour, obj);
  } else {
    for (unsigned i = 0; i < nstmts - 1; i++) {
      /* The lower bound for the constant shift of the i^th statement is 0 */
      (*conflicts)->is_eq[nrows + npar + 1 + i * (nvar + 1) + nvar] = 0;
      for (unsigned j = i + 1; j < nstmts; j++) {
        if (is_adjacent(ddg, i, j)) {
          /* Set the lower bound of the constant shift to be 1. */
          (*conflicts)->is_eq[nrows + npar + 1 + j * (nvar + 1) + nvar] = 0;
          fcg_add_pairwise_edges(fcg, i, j, prog, colour, boundcst,
                                 current_colour, conflicts, obj);
          (*conflicts)->is_eq[nrows + npar + 1 + j * (nvar + 1) + nvar] = 1;
        }
      }
      (*conflicts)->is_eq[nrows + npar + 1 + i * (nvar + 1) + nvar] = 1;
    }
  }

  pluto_matrix_free(obj);
  pluto_constraints_free(boundcst);
  pluto_constraints_free(*conflicts);
  free(conflicts);

  if (options->scc_cluster) {
    fcg_add_intra_scc_edges(fcg, prog);
  } else {
    /* Add edges between different dimensions of the same statement */
    unsigned stmt_offset = 0;
    for (unsigned i = 0; i < nstmts; i++) {
      for (unsigned j = stmt_offset; j < stmt_offset + stmts[i]->dim_orig;
           j++) {
        fcg->vertices[j].fcg_stmt_offset = i;
        for (unsigned k = j + 1; k < stmt_offset + stmts[i]->dim_orig; k++) {
          fcg->adj->val[j][k] = 1;
          fcg->adj->val[k][j] = 1;
        }
      }
      stmt_offset += stmts[i]->dim_orig;

      /* Remove the intra statement dependence constraints. Else, the
       * permutability constraints might be incorrect for rebuilding the fusion
       * conflict graph. */
      pluto_constraints_free(stmts[i]->intra_stmt_dep_cst);
      stmts[i]->intra_stmt_dep_cst = NULL;
    }
  }

  /* Add must distribute edges. Distribution is done only at the outermost
   * level. */
  if (current_colour == 1) {
    add_must_distribute_edges(fcg, prog);
  }
  prog->fcg_const_time += rtclock() - t_start;

  PLUTO_DEBUG(printf("FCG \n"););
  PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj));
  if (options->fuse == kTypedFuse && options->debug) {
    printf("Parallelism preventing edges\n");
    pluto_matrix_print(stdout, par_preventing_adj_mat);
  }

  PLUTO_DEBUG(
      printf("[Pluto] Build FCG: Total number of LP calls in building the "
             "FCG: %ld\n",
             prog->num_lp_calls););
  return fcg;
}

/******************  FCG Colouring Routines **********************************/

/// Prints the colour of each vertex of the FCG.
static void pluto_print_colours(int *colour, PlutoProg *prog) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  unsigned stmt_offset = 0;
  if (options->scc_cluster) {
    for (int i = 0; i < prog->ddg->num_sccs; i++) {
      for (unsigned j = 0; j < prog->ddg->sccs[i].max_dim; j++) {
        int color = colour[stmt_offset + j];
        printf("Colour of dimension %d of Scc %d: %d\n", j, i, color);
      }
      stmt_offset += prog->ddg->sccs[i].max_dim;
    }
    return;
  }

  Stmt **stmts = prog->stmts;
  unsigned nstmts = prog->nstmts;
  for (unsigned i = 0; i < nstmts; i++) {
    for (unsigned j = 0; j < stmts[i]->dim_orig; j++) {
      int color = colour[stmt_offset + j];
      printf("Colour of Dimension %d of Stmt %d: %d\n", j, i, color);
    }
    stmt_offset += stmts[i]->dim_orig;
  }
}

/// Check if it is valid to give colour c to a vertex v in the FCG. The flag
/// is_parallel is set if parallelism preventing edges are supposed to be
/// considered while colouring.
static bool is_valid_colour(int v, int c, Graph *fcg, int *colour,
                            bool is_parallel) {
  unsigned fcg_nVertices = fcg->nVertices;
  for (unsigned i = 0; i < fcg_nVertices; i++) {
    if ((fcg->adj->val[i][v] == 1 || fcg->adj->val[v][i] == 1) &&
        colour[i] == c) {
      return false;
    }

    if (is_parallel) {
      bool par_preventing_edge = par_preventing_adj_mat->val[v][i] ||
                                 par_preventing_adj_mat->val[i][v];
      if (par_preventing_edge && colour[i] == c) {
        return false;
      }
    }
  }
  return true;
}

/// Checks if a vertex was determined to be an unsuitable candidate for
/// colouring. It takes as input a list of vertices and returns true if the
/// input vertex v is present in that list.
static bool is_discarded(unsigned v, int *list, unsigned num) {
  for (unsigned i = 0; i < num; i++) {
    if (list[i] == v)
      return true;
  }
  return false;
}

/// Routine that returns the next vertex to be coloured. Currently returns the
/// next vertex given by the ordering of the input loops. If lp
/// colour flag is turned on, then it returns the vertex which had a non-zero
/// value in the solution of pluto-lp for the SCC to which the given vertex
/// belongs.
static unsigned get_next_min_vertex(unsigned fcg_stmt_offset, unsigned stmt_id,
                                    int *list, unsigned num, int pv,
                                    PlutoProg *prog) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  Stmt **stmts = prog->stmts;
  unsigned min = 0;

  for (unsigned i = 0; i < stmts[stmt_id]->dim_orig; i++) {
    if (!is_discarded(fcg_stmt_offset + i, list, num)) {
      if (options->lpcolour) {
        int scc_id = stmts[stmt_id]->scc_id;
        double *sol = prog->ddg->sccs[scc_id].sol;
        assert(sol != NULL);
        unsigned stmt_offset = npar + 1 + (nvar + 1) * stmt_id + i;
        if (sol[stmt_offset] == 0.0f) {
          continue;
        }
      }
      min = i;
      break;
    }
  }
  return min;
}

/// Returns the first successor SCC that is directly connected to the current
/// SCC.
static int get_min_succ_scc(int scc_id, Graph *ddg, PlutoProg *prog) {
  int num_sccs = ddg->num_sccs;
  int i = scc_id + 1;
  for (; i < num_sccs; i++) {
    if (ddg_sccs_direct_connected(ddg, prog, scc_id, i))
      break;
  }
  return i;
}

/// Returns the first predecessor SCC that is directly connected to the current
/// SCC.
static int get_max_pred_scc(int scc_id, Graph *ddg, PlutoProg *prog) {
  int i = scc_id - 1;
  for (; i >= 0; i--) {
    if (ddg_sccs_direct_connected(ddg, prog, i, scc_id))
      break;
  }
  return i;
}

/// Returns true if SCC2 is a convex successor of SCC1.
static bool is_convex_scc(int scc1, int scc2, Graph *ddg, PlutoProg *prog) {
  int succ_id = get_min_succ_scc(scc1, ddg, prog);
  int pred_id = get_max_pred_scc(scc2, ddg, prog);

  if (pred_id < succ_id) {
    return true;
  }
  return false;
}

/// This disconnects the SCC from other vertices in the DDG by cutting all
/// incoming and outgoing edges from the given SCC.
static void cut_around_scc(int scc_id, PlutoProg *prog) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  Graph *ddg = prog->ddg;
  for (int j = 0; j < ddg->num_sccs; j++) {

    if (scc_id == j)
      continue;

    if ((j < scc_id) && ddg_sccs_direct_connected(ddg, prog, j, scc_id)) {
      PLUTO_DEBUG(
          printf("[colour SCC]: Cutting between scc %d and %d\n", j, scc_id););
      if (options->fuse == kNoFuse) {
        cut_all_sccs(prog, ddg);
      } else {
        cut_between_sccs(prog, ddg, j, scc_id);

        /* You need to cut from a successor node as well */
        for (j = scc_id + 1; j < ddg->num_sccs; j++) {
          if (ddg_sccs_direct_connected(ddg, prog, scc_id, j)) {
            PLUTO_DEBUG(printf("[colour SCC]: Cutting between scc %d and %d\n",
                               scc_id, j););
            cut_between_sccs(prog, ddg, scc_id, j);
            break;
          }
        }
        break;
      }
    } else if (ddg_sccs_direct_connected(ddg, prog, scc_id, j)) {
      PLUTO_DEBUG(
          printf("[colour SCC]: Cutting between scc %d and %d\n", scc_id, j););

      if (options->fuse == kNoFuse) {
        cut_all_sccs(prog, ddg);
      } else {
        cut_between_sccs(prog, ddg, scc_id, j);
      }
      break;
    }
  }
}

/// Colours the input SCC recursively. The statement pos refers to the position
/// of the statement in the list of vertices in the scc and pv refers to the
/// previous vertex. Returns true if the colouring is successful; else returns
/// false.
static bool colour_scc(int scc_id, int *colour, int c, unsigned stmt_pos,
                       int pv, PlutoProg *prog) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  unsigned nvar = prog->nvar;
  Graph *ddg = prog->ddg;
  Graph *fcg = prog->fcg;
  Scc *sccs = ddg->sccs;

  /* TODO: Check if this condition can really happen. */
  if (stmt_pos >= sccs[scc_id].size) {
    return true;
  }

  if (prog->coloured_dims >= sccs[scc_id].max_dim) {
    if (prog->coloured_dims > sccs[scc_id].max_dim) {
      return true;
    }
    PLUTO_DEBUG(printf("[colour SCC]: All Dimensions of statement %d in SCC %d "
                       "have been coloured\n",
                       sccs[scc_id].vertices[stmt_pos], scc_id););
    /* Cut if the SCCs are not already distributed and you cannot colour
     * further. For each SCC that is greater than the current SCC, if there is
     * a dep edge between these SCCs, then cut between these SCCs. The cut has
     * to respect the existing dependence. */

    if (sccs[scc_id].size == 1) {
      for (int j = 0; j < ddg->num_sccs; j++) {
        if (scc_id != j) {
          if ((j < scc_id) && ddg_sccs_direct_connected(ddg, prog, j, scc_id)) {
            PLUTO_DEBUG(printf("[colour SCC]: Cutting between scc %d and %d\n",
                               j, scc_id););
            if (options->fuse == kNoFuse) {
              cut_all_sccs(prog, ddg);
            } else {
              cut_between_sccs(prog, ddg, j, scc_id);
              /* You need to cut from a successor node as well */
              for (int k = scc_id + 1; k < ddg->num_sccs; k++) {
                if (ddg_sccs_direct_connected(ddg, prog, scc_id, k)) {
                  PLUTO_DEBUG(
                      printf("[colour SCC]: Cutting between scc %d and %d\n",
                             scc_id, k););
                  cut_all_sccs(prog, ddg);
                  break;
                }
              }
              break;
            }
          } else if (ddg_sccs_direct_connected(ddg, prog, scc_id, j)) {
            PLUTO_DEBUG(printf("[colour SCC]: Cutting between scc %d and %d\n",
                               scc_id, j););

            if (options->fuse == kNoFuse) {
              cut_all_sccs(prog, ddg);
            } else {
              cut_between_sccs(prog, ddg, scc_id, j);
            }
            break;
          }
        }
      }
    }
    return true;
  }

  unsigned stmt_id = sccs[scc_id].vertices[stmt_pos];
  unsigned fcg_offset = ddg->vertices[stmt_id].fcg_stmt_offset;
  int list[nvar];
  unsigned num_discarded = 0;
  bool is_parallel = false;

  while (num_discarded != nvar) {
    unsigned j =
        get_next_min_vertex(fcg_offset, stmt_id, list, num_discarded, pv, prog);
    if (options->scc_cluster) {
      PLUTO_DEBUG(printf("[Colour SCC] Trying Colouring dimension %d of scc %d "
                         "with colour %d\n",
                         j, scc_id, c););
    } else {
      PLUTO_DEBUG(
          printf("[Colour SCC] Trying Colouring dimension %d of statement "
                 "%d with colour %d\n",
                 j, stmt_id, c););
    }

    unsigned v = fcg_offset + j;

    /* Skip the dimension if it is already coloured with a different colour.
     * Else, check if the existing colour is fine. This is done as opposed to
     * undoing the existing colour and then redoing it in the next step once
     * the FCG is rebuilt. */
    if (colour[v] > 0 && colour[v] != c) {
      PLUTO_DEBUG(printf("[Colour SCC]Dimension %d of statement %d already "
                         "coloured with colour %d\n",
                         j, stmt_id, colour[v]););
      list[num_discarded] = v;
      num_discarded++;
      continue;
    }

    /* Cannot colour a vertex with a self edge.
     * This dimension is not permutable */
    if (fcg->adj->val[v][v] != 0) {
      list[num_discarded] = v;
      num_discarded++;
      continue;
    }

    /* FIXME: This check is redundant and is covered in the next condition. */
    if (pv >= 0 && is_adjacent(fcg, v, pv)) {
      list[num_discarded] = v;
      num_discarded++;
      continue;
    }

    /* Check if this is a valid colour */
    if (is_valid_colour(v, c, fcg, colour, is_parallel)) {
      colour[v] = c;
      /* If this is a valid colour, then try colouring the next vertex in the
       * SCC */
      if (colour_scc(scc_id, colour, c, stmt_pos + 1, v, prog)) {
        PLUTO_DEBUG(printf("[Colour SCC] Colouring dimension %d", j););
        PLUTO_DEBUG(printf("of statement %d with colour %d\n", stmt_id, c););
        return true;
      } else {
        list[num_discarded] = v;
        num_discarded++;
        PLUTO_DEBUG(
            printf("[Colour SCC] Unable to colour dimension %d of", j););
        PLUTO_DEBUG(printf("statement %d with colour %d\n", stmt_id, c););
        /* Undo the colouring. Try the next vertex. */
        colour[v] = 0;
      }
    } else {
      colour[v] = 0;
      list[num_discarded] = v;
      num_discarded++;
    }
  }
  return false;
}

/// Checks if the input SCC (given by scc_id) is connected by must distribute
/// edges with some scc that was numbered less than scc_id.
static bool scc_has_must_distribute_edges(Graph *fcg, Graph *ddg, int scc_id,
                                          PlutoProg *prog) {
  /* If the scc corresponds to a scalar statement, then there is no
   * corresponding vertex in the FCG. Trivially in such cases, there are no must
   * distribute edges. Hence bail out and return false. */
  if (ddg->sccs[scc_id].max_dim == 0)
    return false;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  for (int i = 0; i < scc_id; i++) {
    if (ddg->sccs[i].max_dim == 0)
      continue;
    if (ddg_sccs_direct_connected(ddg, prog, i, scc_id))
      continue;
    if (!options->scc_cluster) {
      unsigned stmt1 = ddg->sccs[i].vertices[0];
      unsigned stmt2 = ddg->sccs[scc_id].vertices[0];
      unsigned v1 = ddg->vertices[stmt1].fcg_stmt_offset;
      unsigned v2 = ddg->vertices[stmt2].fcg_stmt_offset;
      if (is_adjacent(fcg, v1, v2)) {
        return true;
      }
    } else {
      unsigned v1 = ddg->sccs[i].fcg_scc_offset;
      unsigned v2 = ddg->sccs[scc_id].fcg_scc_offset;
      if (is_adjacent(fcg, v1, v2))
        return true;
    }
  }
  return false;
}

/// Returns SCCs that are convex successors of the input SCC.
static int *get_convex_successors(int scc_id, PlutoProg *prog,
                                  unsigned *num_convex_successors) {
  int *convex_successors = NULL;
  Graph *ddg = prog->ddg;
  int num_sccs = ddg->num_sccs;

  unsigned num_successors = 0;

  for (int i = scc_id + 1; i < num_sccs; i++) {
    if (scc_has_must_distribute_edges(prog->fcg, ddg, i, prog))
      break;

    if (is_convex_scc(scc_id, i, ddg, prog)) {
      if (convex_successors == NULL) {
        convex_successors = (int *)malloc(num_sccs * sizeof(int));
      }
      convex_successors[num_successors++] = i;
    }
  }
  *num_convex_successors = num_successors;
  return convex_successors;
}

/// Returns SCCs that are convex successors of the given SCC and have a parallel
/// dimension.
static int *
get_convex_parallel_successors(int scc_id, PlutoProg *prog,
                               unsigned *num_convex_par_successors) {
  PlutoContext *context = prog->context;
  Scc *sccs = prog->ddg->sccs;
  int num_sccs = prog->ddg->num_sccs;
  int *convex_par_successors = NULL;
  unsigned par_successors = 0;
  unsigned num;
  int *convex_successors = get_convex_successors(scc_id, prog, &num);
  PLUTO_DEBUG(printf("Num Convex successors for Scc %d : %d \n", scc_id, num););

  for (unsigned i = 0; i < num; i++) {
    if (!sccs[convex_successors[i]].is_parallel)
      continue;

    if (convex_par_successors == NULL) {
      convex_par_successors = (int *)malloc(num_sccs * sizeof(int));
    }
    convex_par_successors[par_successors++] = convex_successors[i];
  }
  PLUTO_DEBUG(printf("Num parallel convex successors for Scc %d : %d \n",
                     scc_id, par_successors););
  free(convex_successors);
  *num_convex_par_successors = par_successors;
  return convex_par_successors;
}

/// Returns true if there is a parallelism preventing edge between vertex v and
/// any vertex i which has been coloured with the current_colour.
static bool is_colour_par_preventing(int v, int *colour, int current_colour) {
  for (unsigned i = 0; i < par_preventing_adj_mat->nrows; i++) {
    if (colour[i] == current_colour && (par_preventing_adj_mat->val[v][i] ||
                                        par_preventing_adj_mat->val[i][v])) {
      return true;
    }
  }
  return false;
}

/// Returns the common parallel dims of convex successors that can be coloured
/// with a dimension of the current scc. A dimension is colourable if it is
/// parallel and does not have a self edge in the FCG.
static int *get_common_parallel_dims(int scc_id, int *convex_successors,
                                     unsigned num_convex_successors,
                                     int *colour, int current_colour,
                                     bool *is_colourable, PlutoProg *prog) {
  bool is_parallel = true;
  Graph *ddg = prog->ddg;
  Graph *fcg = prog->fcg;
  Scc *sccs = ddg->sccs;

  int *common_dims = NULL;
  unsigned scc_offset = sccs[scc_id].fcg_scc_offset;
  for (unsigned k = 0; k < sccs[scc_id].max_dim; k++) {
    if (colour[scc_offset + k] != 0 || !is_colourable[k])
      continue;
    for (unsigned i = 0; i < num_convex_successors; i++) {
      int succ_scc = convex_successors[i];
      unsigned succ_scc_offset = sccs[succ_scc].fcg_scc_offset;
      for (unsigned j = 0; j < sccs[succ_scc].max_dim; j++) {
        unsigned v = succ_scc_offset + j;
        /* The vertex can be coloured if there is no self edge on j,
         * no edge between dimension j and k in the fcg, and there is
         * no vertex adjacent to j that is already coloured. Also
         * vertex j must be parallel and fusing with dimension k
         * must not hinder parallelism */
        if (colour[v] == 0 && !fcg->adj->val[v][v] &&
            !is_adjacent(fcg, v, scc_offset + k) &&
            is_valid_colour(v, current_colour, fcg, colour, is_parallel) &&
            !par_preventing_adj_mat->val[v][v] &&
            !(par_preventing_adj_mat->val[v][scc_offset + k] ||
              par_preventing_adj_mat->val[scc_offset + k][v])) {
          if (common_dims == NULL) {
            common_dims = (int *)malloc(sizeof(int) * sccs[scc_id].max_dim);
            bzero(common_dims, sccs[scc_id].max_dim * sizeof(int));
          }
          /* If you have found one dimension in a convex successor then
           * check the next convex successor. Hence the common_dims array
           * indicates the number of successors that can be fused with the
           * kth dimension of scc scc_id */
          common_dims[k]++;
          break;
        }
      }
    }
  }
  return common_dims;
}

/// Returns the first dimension which has the maximum number of common dims.
/// This denotes the dimension that can be coloured with the maximum number of
/// successors. This is the greedy choice in the DFP framework. If there are no
/// common dims, then it returns -1.
static int get_colouring_dim(int *common_dims, unsigned max_dim) {
  if (common_dims == NULL) {
    return -1;
  }

  int max = 0;
  int dim = -1;
  for (unsigned i = 0; i < max_dim; i++) {
    if (common_dims[i] > max) {
      max = common_dims[i];
      dim = i;
    }
  }
  return dim;
}

/// Colours sccs listed in convex_successors with current_colour. k is the
/// vertex that was coloured previously.
static void colour_convex_successors(int k, int *convex_successors,
                                     unsigned num_successors, int *colour,
                                     int current_colour, PlutoProg *prog) {
  PlutoContext *context = prog->context;
  Graph *fcg = prog->fcg;
  Scc *sccs = prog->ddg->sccs;
  bool is_parallel = true;

  for (unsigned i = 0; i < num_successors; i++) {
    int scc_id = convex_successors[i];
    unsigned max_dim = sccs[scc_id].max_dim;
    unsigned scc_offset = sccs[scc_id].fcg_scc_offset;
    for (unsigned j = 0; j < max_dim; j++) {
      unsigned v = scc_offset + j;
      bool colourable_successor =
          colour[v] == 0 && !fcg->adj->val[v][v] &&
          !par_preventing_adj_mat->val[v][k] &&
          !par_preventing_adj_mat->val[v][v] &&
          is_valid_colour(v, current_colour, fcg, colour, is_parallel);
      if (!colourable_successor)
        continue;

      PLUTO_DEBUG(printf("[pluto] Colouring dimension %d of Scc", j););
      PLUTO_DEBUG(printf("%d with colour %d\n", scc_id, current_colour););
      colour[v] = current_colour;
      sccs[scc_id].is_scc_coloured = true;
      sccs[scc_id].has_parallel_hyperplane = true;
      break;
    }
  }
}

/// This routine implements the greedy clustering heuristic in typed fuse. The
/// scc being coloured has at least one parallel dimension. It looks at the
/// successors that are convex with the current SCC (scc_id) and finds the
/// parallel dimensions that are common with dimensions of the current SCC and
/// can be coloured. The dimension of the SCC scc_id with the maximum common
/// successors is chosen for colouring.
static bool colour_scc_cluster_greedy(int scc_id, int *colour,
                                      int current_colour, PlutoProg *prog) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  Graph *ddg = prog->ddg;
  Graph *fcg = prog->fcg;
  Scc *sccs = ddg->sccs;

  unsigned v = sccs[scc_id].fcg_scc_offset;
  unsigned max_dim = sccs[scc_id].max_dim;
  unsigned num_convex_successors = 0;

  /* Get parallel dimensions of the input scc */
  bool *parallel_dims = (bool *)malloc(max_dim * sizeof(bool));
  bzero(parallel_dims, max_dim * sizeof(bool));

  bool is_parallel = true;

  /* find parallel dims for the current SCC */
  unsigned num_parallel_dims = 0;
  for (unsigned i = 0; i < max_dim; i++) {
    bool is_dim_parallel =
        (colour[v + i] == 0 && !fcg->adj->val[v + i][v + i] &&
         !par_preventing_adj_mat->val[v + i][v + i] &&
         is_valid_colour(v + i, current_colour, fcg, colour, is_parallel));
    if (is_dim_parallel) {
      parallel_dims[i] = true;
      num_parallel_dims++;
    }
  }

  if (num_parallel_dims == 0) {
    free(parallel_dims);
    return false;
  }

  int *convex_successors =
      get_convex_parallel_successors(scc_id, prog, &num_convex_successors);

  /* If there are no convex successors, colour this scc */
  if (num_convex_successors == 0) {
    for (unsigned i = 0; i < max_dim; i++) {
      if (parallel_dims[i]) {
        colour[v + i] = current_colour;
        sccs[scc_id].is_scc_coloured = true;
        sccs[scc_id].has_parallel_hyperplane = true;
        PLUTO_DEBUG(printf("Dimension %d of SCC %d ", i, scc_id););
        PLUTO_DEBUG(printf("coloured with colour %d\n", current_colour););
        free(parallel_dims);
        return true;
      }
    }
  }

  int *common_dims = NULL;
  /* get common dims that can be coloured with current_colour */
  common_dims =
      get_common_parallel_dims(scc_id, convex_successors, num_convex_successors,
                               colour, current_colour, parallel_dims, prog);
  if (options->debug) {
    printf("common dims for SCC %d\n", scc_id);
    if (common_dims != NULL) {
      for (unsigned i = 0; i < max_dim; i++) {
        printf("%d, %d\n", i, common_dims[i]);
      }
    }
  }

  /* Choose the colouring dimension. If there are no common dims with the
   * colouring SCC, choose one of the parallel dims */
  int colouring_dim = get_colouring_dim(common_dims, max_dim);

  free(common_dims);
  if (colouring_dim == -1) {
    for (unsigned i = 0; i < max_dim; i++) {
      if (parallel_dims[i]) {
        colour[v + i] = current_colour;
        sccs[scc_id].is_scc_coloured = true;
        sccs[scc_id].has_parallel_hyperplane = true;
        PLUTO_DEBUG(printf("Dimension %d of SCC %d ", i, scc_id););
        PLUTO_DEBUG(printf("coloured with colour %d\n", current_colour););
        free(parallel_dims);
        free(convex_successors);
        return true;
      }
    }
  }
  colour[v + colouring_dim] = current_colour;
  sccs[scc_id].is_scc_coloured = true;
  sccs[scc_id].has_parallel_hyperplane = true;
  PLUTO_DEBUG(printf("Dimension %d of SCC %d ", colouring_dim, scc_id););
  PLUTO_DEBUG(printf("coloured with colour %d\n", current_colour););

  colour_convex_successors(v + colouring_dim, convex_successors,
                           num_convex_successors, colour, current_colour, prog);

  free(convex_successors);
  free(parallel_dims);
  return true;
}

/// Cuts the SCC given by scc_id from its immediate predecessor.
static void cut_from_predecessor(int scc_id, PlutoProg *prog) {
  Graph *ddg = prog->ddg;
  for (int i = scc_id - 1; i >= 0; i--) {
    if (ddg_sccs_direct_connected(ddg, prog, i, scc_id)) {
      cut_between_sccs(prog, ddg, i, scc_id);
    }
  }
}

/// Returns a convex successor with the smallest scc_id that is (directly)
/// connected to the current scc.
static int get_min_convex_successor(int scc_id, PlutoProg *prog) {
  int min_scc_id = -1;
  unsigned num;
  int *convex_successors = get_convex_successors(scc_id, prog, &num);
  /* TODO: Replace this by iterating over the list of convex successors and
   * looking for an SCC that has at least one dimension that is not coloured */
  for (unsigned i = 0; i < num; i++) {
    min_scc_id = convex_successors[i];
    if (ddg_sccs_direct_connected(prog->ddg, prog, scc_id, min_scc_id))
      break;
  }
  if (num > 0) {
    free(convex_successors);
  }
  return min_scc_id;
}

/// Returns the list of vertices of the FCG corresponding to the dimensions of
/// the current SCC that can possibly be coloured. The discarded list has the
/// vertices of the current SCC that were found to be unsuitable for colouring.
static bool *get_colourable_dims(int scc_id, PlutoProg *prog, int *colour,
                                 int *discarded_list, unsigned num_discarded,
                                 unsigned *num) {
  PlutoContext *context = prog->context;
  Graph *fcg = prog->fcg;
  unsigned max_dim = prog->ddg->sccs[scc_id].max_dim;
  unsigned num_col_dims = 0;
  unsigned scc_offset = prog->ddg->sccs[scc_id].fcg_scc_offset;
  bool *colourable_dims = (bool *)malloc(max_dim * sizeof(bool));
  bzero(colourable_dims, max_dim * sizeof(bool));
  PLUTO_DEBUG(printf("Num vertices discarded till now %d\n", num_discarded););

  for (unsigned i = 0; i < max_dim; i++) {
    unsigned v = scc_offset + i;
    if (colour[v] != 0 || is_adjacent(fcg, v, v) ||
        is_discarded(v, discarded_list, num_discarded)) {
      continue;
    }
    colourable_dims[i] = 1;
    num_col_dims++;
  }
  *num = num_col_dims;
  return colourable_dims;
}

/// For each dimension i of current scc (scc_id), it returns the number of sccs
/// in scc_list that can be fused with i. The returned array is NULL if none of
/// the SCCs in the scc_list is fusable with any dimension of the current scc.
static int *get_common_dims(int scc_id, int *scc_list, unsigned num_sccs,
                            bool *colourable_dims, unsigned num_dims,
                            int *colour, int current_colour, PlutoProg *prog) {
  bool check_parallel = false;
  Scc *sccs = prog->ddg->sccs;
  Graph *fcg = prog->fcg;
  int *common_dims = NULL;
  unsigned scc_offset = sccs[scc_id].fcg_scc_offset;
  unsigned max_dim = sccs[scc_id].max_dim;

  for (unsigned i = 0; i < max_dim; i++) {
    if (!colourable_dims[i])
      continue;
    unsigned v = scc_offset + i;
    for (unsigned j = 0; j < num_sccs; j++) {
      int scc2 = scc_list[j];
      unsigned scc2_offset = sccs[scc2].fcg_scc_offset;
      for (unsigned k = 0; k < sccs[scc2].max_dim; k++) {
        unsigned v2 = scc2_offset + k;
        if (colour[v2] != 0)
          continue;
        if (is_adjacent(fcg, v, v2) || fcg->adj->val[v2][v2])
          continue;
        if (!is_valid_colour(v2, current_colour, fcg, colour, check_parallel))
          continue;
        if (common_dims == NULL) {
          common_dims = (int *)malloc(max_dim * sizeof(int));
          bzero(common_dims, max_dim * sizeof(int));
        }
        common_dims[i]++;
        break;
      }
    }
  }
  return common_dims;
}

/// Returns the convex predecessors of min_scc_id which are convex successors
/// of scc_id. Min_scc_id is a convex successor of scc_id. Hence scc_id will be
/// present in the list of returned convex predecessors.
static int *get_convex_preds_from_convex_successors(
    int min_scc_id, int scc_id, int *convex_successors,
    unsigned num_convex_successors, unsigned *num_preds) {
  int *pred_list = NULL;
  unsigned num = 0;
  for (unsigned i = 0; i < num_convex_successors; i++) {
    if (min_scc_id < convex_successors[i])
      continue;
    if (pred_list == NULL) {
      pred_list = (int *)malloc(num_convex_successors * sizeof(int));
    }
    if (convex_successors[i] == min_scc_id)
      pred_list[num++] = scc_id;
    else
      pred_list[num++] = convex_successors[i];
  }
  *num_preds = num;
  return pred_list;
}

/// Returns a dimension of an SCC (vertex in the FCG) that can be coloured next.
static int get_next_min_vertex_scc_cluster(int scc_id, PlutoProg *prog,
                                           unsigned num_discarded,
                                           int *discarded_list, int *colour,
                                           int current_colour) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  Scc *sccs = prog->ddg->sccs;
  Graph *fcg = prog->fcg;
  unsigned max_dim = sccs[scc_id].max_dim;
  unsigned scc_offset = sccs[scc_id].fcg_scc_offset;
  if (options->lpcolour) {
    unsigned num_dims;
    bool *colourable_dims = get_colourable_dims(
        scc_id, prog, colour, discarded_list, num_discarded, &num_dims);
    /* If there are no colourable dimensions, then the current scc cannot be
     * coloured */
    if (num_dims == 0) {
      PLUTO_DEBUG(printf("No colourable dims\n"););
      free(colourable_dims);
      return -1;
    }
    if (options->debug) {
      for (unsigned i = 0; i < max_dim; i++) {
        if (colourable_dims[i]) {
          printf("Dimension %d of Scc %d is colourable\n", i, scc_id);
        } else {
          printf("Dimension %d of Scc %d is not colourable\n", i, scc_id);
        }
      }
    }
    unsigned num_convex_successors;
    int *convex_successors =
        get_convex_successors(scc_id, prog, &num_convex_successors);
    if (num_convex_successors == 0) {
      /* There is at least one colourable dimension. Hence the following return
       * is guaranteed. */
      for (unsigned i = 0; i < max_dim; i++) {
        if (colourable_dims[i]) {
          free(colourable_dims);
          PLUTO_DEBUG(
              printf(
                  "No convex successors. Returning vertex %d for colouring\n",
                  i););
          return scc_offset + i;
        }
      }
    }

    int min_scc_id = get_min_convex_successor(scc_id, prog);
    PLUTO_DEBUG(printf("Minimum convex successor for scc %d: %d\n", scc_id,
                       min_scc_id););
    /* There is at least one convex successor */
    assert(min_scc_id != -1);
    unsigned succ_dims;
    bool *succ_colourable_dims = get_colourable_dims(
        min_scc_id, prog, colour, discarded_list, num_discarded, &succ_dims);

    /* Get the predecessors of the smallest convex successor */
    unsigned num_preds;
    int *pred_list = get_convex_preds_from_convex_successors(
        min_scc_id, scc_id, convex_successors, num_convex_successors,
        &num_preds);

    /* Get common dims among the predecessors of the min scc */
    int *common_dims =
        get_common_dims(min_scc_id, pred_list, num_preds, succ_colourable_dims,
                        succ_dims, colour, current_colour, prog);

    free(pred_list);
    free(succ_colourable_dims);
    free(convex_successors);
    /* If there are no common dims then return the first colourable dimension */
    if (common_dims == NULL) {
      for (unsigned i = 0; i < max_dim; i++) {
        if (colourable_dims[i]) {
          free(colourable_dims);
          PLUTO_DEBUG(
              printf("No common dims. Returning vertex %d for colouring\n",
                     i););
          return scc_offset + i;
        }
      }
    }
    unsigned succ_scc_dim = sccs[min_scc_id].max_dim;
    if (options->debug) {
      for (unsigned i = 0; i < succ_scc_dim; i++) {
        printf("Common dims for %d :%d\n", i, common_dims[i]);
      }
    }
    /* This dimension dim of the SCC allows colouring of maximum number of
     * predecessors. Find a corresponding dimension in the current scc that can
     * be coloured with this dimension */
    int dim = get_colouring_dim(common_dims, succ_scc_dim);
    free(common_dims);
    PLUTO_DEBUG(printf("Colouring dim of SCC %d: %d\n", min_scc_id, dim););
    int fcg_vertex = sccs[min_scc_id].fcg_scc_offset + dim;
    for (unsigned i = 0; i < max_dim; i++) {
      if (colourable_dims[i] && !is_adjacent(fcg, scc_offset + i, fcg_vertex)) {
        free(colourable_dims);
        return scc_offset + i;
      }
    }
    /* There is a colourable dimension; however, it cannot be fused with the
     * convex successor. In that case return the first colourable dimension of
     * the current scc */
    for (unsigned i = 0; i < max_dim; i++) {
      if (colourable_dims[i]) {
        free(colourable_dims);
        PLUTO_DEBUG(
            printf("Any colourable dimension has a fusion preventing edge with "
                   "the successor. Returning vertex %d for colouring\n",
                   i););
        return scc_offset + i;
      }
    }
    /* This part of code should not be reachable. However, it is retained for
     * testing / debugging purposes */
    printf("Num hyperplanes found till now %d\n", prog->num_hyperplanes);
    printf("Colouring SCC %d\n", scc_id);
    print_scc_vertices(scc_id, prog->ddg);
    assert(0);
  }

  /* Normal brute force heuristic */
  for (unsigned i = 0; i < max_dim; i++) {
    unsigned v = scc_offset + i;
    if (!is_discarded(v, discarded_list, num_discarded)) {
      return v;
    }
  }
  /* If none of the vertices are colourable */
  return -1;
}

/// Colours an SCC of the FCG in the clustered approach.
static bool colour_scc_cluster(int scc_id, int *colour, int current_colour,
                               PlutoProg *prog) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  Graph *fcg = prog->fcg;
  Scc *sccs = prog->ddg->sccs;

  unsigned max_dim = prog->ddg->sccs[scc_id].max_dim;
  /* All dimensions of the current SCC have already been coloured */
  if (prog->coloured_dims > max_dim)
    return true;

  if (prog->coloured_dims == max_dim) {
    if (!options->delayed_cut) {
      cut_around_scc(scc_id, prog);
    }
    return true;
  }

  bool hybrid_cut = options->hybridcut && sccs[scc_id].has_parallel_hyperplane;
  /* If the SCC has a parallel hyperplane and the fusion strategy is hybrid,
   * then use max fuse instead of the greedy typed fuse heuristic */
  if (options->fuse == kTypedFuse && !sccs[scc_id].is_scc_stencil &&
      sccs[scc_id].is_parallel && !hybrid_cut) {
    if (colour_scc_cluster_greedy(scc_id, colour, current_colour, prog)) {
      sccs[scc_id].has_parallel_hyperplane = true;
      return true;
    } else {
      /* Colouring might fail because of a parallelism preventing edge.
       * Hence cut between SCCs and try colouring again. */
      cut_from_predecessor(scc_id, prog);
      PLUTO_DEBUG(
          printf("Updating FCG between SCCs %d and %d\n", scc_id, scc_id - 1););
      update_fcg_between_sccs(fcg, scc_id - 1, scc_id, prog);

      if (colour_scc_cluster_greedy(scc_id, colour, current_colour, prog)) {
        sccs[scc_id].has_parallel_hyperplane = true;
        return true;
      }
      /* Colouring the cluster has failed due to a permute
       * or fusion preventing edge. Hence FCG has to be rebuilt. */
      PLUTO_DEBUG(printf("Unable to colour scc %d\n", scc_id););
      return false;
    }
  }

  unsigned scc_offset = prog->ddg->sccs[scc_id].fcg_scc_offset;

  bool check_parallel = false;
  int *disc_list = (int *)malloc(max_dim * sizeof(int));
  unsigned num_discarded = 0;
  do {
    int v = get_next_min_vertex_scc_cluster(scc_id, prog, num_discarded,
                                            disc_list, colour, current_colour);
    PLUTO_DEBUG(printf("Trying vertex %d for colouring \n", v););
    if (v == -1) {
      free(disc_list);
      return false;
    }
    /* Used for debugging purposes */
    int i = v - scc_offset;
    if (colour[v] > 0 && colour[v] != current_colour) {
      PLUTO_DEBUG(printf("Dimension %d of SCC %d ", i, scc_id););
      PLUTO_DEBUG(printf("already coloured with colour %d\n", colour[v]););
      disc_list[num_discarded] = v;
      num_discarded++;
      continue;
    }

    /* Cannot colour a vertex with a self edge. This will not be
     * covered in the next case as the vertex v is not coloured in
     * the first place */
    if (fcg->adj->val[v][v] == 1) {
      disc_list[num_discarded] = v;
      num_discarded++;
      continue;
    }

    /* Check if there is an adjacent vertex with the same colour.
     * In case of typed fuse it checks if there is an adjacent vertex
     * with the same colour and has a parallelism preventing edge */
    if (is_valid_colour(v, current_colour, fcg, colour, check_parallel)) {
      if (options->fuse == kTypedFuse && sccs[scc_id].is_parallel &&
          is_colour_par_preventing(v, colour, current_colour)) {
        disc_list[num_discarded] = v;
        num_discarded++;
        continue;
      }
      colour[v] = current_colour;
      PLUTO_DEBUG(printf("Colouring dimension %d of SCC %d ", i, scc_id););
      PLUTO_DEBUG(printf("with colour %d\n", colour[v]););
      free(disc_list);
      return true;
    }
    disc_list[num_discarded] = v;
    num_discarded++;
  } while (num_discarded != max_dim);
  free(disc_list);
  return false;
}

/// Returns the colours of the vertices of the original FCG from the colours of
/// the vertices of the SCC-clustered FCG.
static int *get_vertex_colour_from_scc_colour(PlutoProg *prog, int *colour,
                                              bool *has_parallel_hyperplane) {
  unsigned nvar = prog->nvar;
  unsigned nstmts = prog->nstmts;
  Stmt **stmts = prog->stmts;
  Scc *sccs = prog->ddg->sccs;

  int *stmt_colour = (int *)malloc(nstmts * (nvar) * sizeof(int));
  bzero(stmt_colour, nvar * nstmts * sizeof(int));
  for (unsigned i = 0; i < nstmts; i++) {
    int scc_id = stmts[i]->scc_id;
    unsigned scc_offset = sccs[scc_id].fcg_scc_offset;
    for (unsigned j = 0; j < stmts[i]->dim_orig; j++) {
      stmt_colour[i * (nvar) + j] = colour[scc_offset + j];
    }
  }
  return stmt_colour;
}

/// Some properties of SCCs are temporarily assigned to vertices in order to
/// carry these properties across updates of the DDG, which changes the number
/// and ids of SCCs in the DDG. Properties that are to be carried across updates
/// are given as arguments.
static void get_vertex_properties_from_scc_properties(
    PlutoProg *prog, bool *has_parallel_hyperplane, bool *is_stencil) {
  Scc *sccs = prog->ddg->sccs;
  for (unsigned i = 0; i < prog->nstmts; i++) {
    int scc_id = prog->stmts[i]->scc_id;
    has_parallel_hyperplane[i] = sccs[scc_id].has_parallel_hyperplane;
    is_stencil[i] = sccs[scc_id].is_scc_stencil;
  }
}

/// The routine sets the properties of SCCs given in input from vertex
/// properties. These were temporarily moved from scc properties to vertices
/// during ddg update.
static void set_scc_properties_from_vertex_properties(
    PlutoProg *prog, bool *has_parallel_hyperplane, bool *is_stencil) {
  Scc *sccs = prog->ddg->sccs;
  int num_sccs = prog->ddg->num_sccs;
  for (int i = 0; i < num_sccs; i++) {
    unsigned stmt_id = sccs[i].vertices[0];
    sccs[i].has_parallel_hyperplane = has_parallel_hyperplane[stmt_id];
    sccs[i].is_scc_stencil = is_stencil[stmt_id];
  }
}

/// Returns the colours corresponding to the clustered FCG from the colours of
/// the statements. The routine picks the colour of the statement whose
/// dimensionality is the same as the dimensionality of the SCC as the colour of
/// the SCC.
static int *get_scc_colours_from_vertex_colours(PlutoProg *prog,
                                                int *stmt_colour,
                                                int current_colour,
                                                unsigned nvertices,
                                                bool *has_parallel_hyperplane) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  unsigned nvar = prog->nvar;
  Stmt **stmts = prog->stmts;
  int num_sccs = prog->ddg->num_sccs;
  Scc *sccs = prog->ddg->sccs;

  int *scc_colour = (int *)malloc(nvertices * sizeof(int));
  bzero(scc_colour, nvertices * sizeof(int));

  unsigned scc_offset = 0;
  int stmt_id = -1;

  for (int i = 0; i < num_sccs; i++) {
    sccs[i].is_scc_coloured = false;
    for (unsigned j = 0; j < sccs[i].size; j++) {
      stmt_id = sccs[i].vertices[j];
      if (sccs[i].max_dim == stmts[stmt_id]->dim_orig)
        break;
    }
    assert(stmt_id >= 0);
    for (unsigned j = 0; j < sccs[i].max_dim; j++) {
      if (stmt_colour[(stmt_id * nvar) + j] == current_colour) {
        sccs[i].is_scc_coloured = true;
      }
      scc_colour[scc_offset + j] = stmt_colour[stmt_id * (nvar) + j];
    }
    sccs[i].fcg_scc_offset = scc_offset;
    scc_offset += sccs[i].max_dim;
    if (options->fuse == kTypedFuse) {
      sccs[i].has_parallel_hyperplane = has_parallel_hyperplane[stmt_id];
    }
  }
  return scc_colour;
}

/// Routine to rebuild the FCG in the clustered approach. As SCC ids may change
/// when SCCs are recomputed, the colours for each statement are computed and
/// then the colours for the updated sccs are obtained using statement colours.
static int *rebuild_scc_cluster_fcg(PlutoProg *prog, int *colour, int c) {
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;
  bool *has_parallel_hyperplane = NULL;
  bool *is_stencil = NULL;
  Graph *fcg = prog->fcg;
  Graph *ddg = prog->ddg;

  if (options->fuse == kTypedFuse) {
    has_parallel_hyperplane = (bool *)malloc((prog->nstmts) * sizeof(bool));
    is_stencil = (bool *)malloc((prog->nstmts) * sizeof(bool));
    get_vertex_properties_from_scc_properties(prog, has_parallel_hyperplane,
                                              is_stencil);
  }
  int *stmt_colour =
      get_vertex_colour_from_scc_colour(prog, colour, has_parallel_hyperplane);
  free_scc_vertices(ddg);

  /* You can update the DDG but do not update the FCG. Doing otherwise will
   * remove edges that prevent permutation, which is unsound. */
  ddg_update(ddg, prog);
  PLUTO_DEBUG(printf("DDG after colouring with colour %d\n", c););
  PLUTO_DEBUG(pluto_matrix_print(stdout, ddg->adj););
  ddg_compute_scc(prog);
  compute_scc_vertices(ddg);
  int num_sccs = prog->ddg->num_sccs;

  unsigned nvertices = 0;

  for (int i = 0; i < num_sccs; i++) {
    nvertices += prog->ddg->sccs[i].max_dim;
  }

  int *scc_colour = get_scc_colours_from_vertex_colours(
      prog, stmt_colour, c, nvertices, has_parallel_hyperplane);
  if (options->fuse == kTypedFuse) {
    set_scc_properties_from_vertex_properties(prog, has_parallel_hyperplane,
                                              is_stencil);
    free(is_stencil);
  }
  prog->fcg = build_fusion_conflict_graph(prog, scc_colour, nvertices, c);

  /* These two have to be reset in the clustered approach as
   * SCCs will change when the FCG is rebuilt and
   * they will be revisited during colouring */
  prog->fcg->num_coloured_vertices = 0;
  prog->total_coloured_stmts[c - 1] = 0;
  prog->fcg->to_be_rebuilt = false;

  if (options->fuse == kTypedFuse && options->debug) {
    printf("Parallel Sccs:");
    for (int i = 0; i < num_sccs; i++) {
      if (prog->ddg->sccs[i].is_parallel)
        printf("%d,", i);
    }
    printf("\n");
  }

  graph_free(fcg);
  free(colour);
  free(stmt_colour);
  free(has_parallel_hyperplane);
  return scc_colour;
}

/// Adds a scalar hyperplane between two SCCs. Note that the SCCs might not be
/// connected. Ideally, this routine can be moved to pluto.c (or framework.c)
/// and appropriate changes can be made in DDG cut routines.
static void pluto_add_scalar_hyperplanes_between_sccs(PlutoProg *prog, int scc1,
                                                      int scc2) {
  Stmt **stmts = prog->stmts;
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  unsigned nstmts = prog->nstmts;

  pluto_prog_add_hyperplane(prog, prog->num_hyperplanes, H_SCALAR);

  for (unsigned i = 0; i < nstmts; i++) {
    pluto_stmt_add_hyperplane(stmts[i], H_SCALAR, stmts[i]->trans->nrows);
    for (unsigned j = 0; j < nvar + npar; j++) {
      stmts[i]->trans->val[stmts[i]->trans->nrows - 1][j] = 0;
    }
    if (stmts[i]->scc_id < scc2) {
      stmts[i]->trans->val[stmts[i]->trans->nrows - 1][nvar + npar] = 0;
    } else {
      stmts[i]->trans->val[stmts[i]->trans->nrows - 1][nvar + npar] = 1;
    }
  }
}

/// Colours all SCCs with a colour c. Returns the current colouring of the FCG.
static int *colour_fcg_scc_based(int c, int *colour, PlutoProg *prog) {
  Graph *ddg = prog->ddg;
  Graph *fcg = prog->fcg;
  int nsccs = ddg->num_sccs;
  bool is_parallel_scc_coloured = false;
  int prev_scc = -1;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  for (int i = 0; i < nsccs; i++) {
    double t_start = rtclock();

    /* In the clustering approach, when the FCG is rebuilt, the DDG is updated.
     * However, if some SCCs were coloured before rebuilding the FCG, we don't
     * have to re-colour those SCCs again. If the FCG has to be rebuilt, then
     * SCC ids would not have changed from the previous colouring. */
    if (options->scc_cluster &&
        (prog->ddg->sccs[i].is_scc_coloured || ddg->sccs[i].max_dim < c)) {
      fcg->num_coloured_vertices += ddg->sccs[i].max_dim;
      prog->total_coloured_stmts[c - 1] += ddg->sccs[i].size;
      prev_scc = i;
      prog->fcg_colour_time += rtclock() - t_start;
      continue;
    }

    /* From the second scc, check if the two sccs must be distributed. */
    if (i >= 1 && scc_has_must_distribute_edges(fcg, ddg, i, prog)) {
      pluto_add_scalar_hyperplanes_between_sccs(prog, prev_scc, i);
      PLUTO_DEBUG(
          printf("Updating FCG between SCCs %d and %d\n", prev_scc, i););
      update_fcg_between_sccs(fcg, prev_scc, i, prog);
      /* The scalar cut might satisfy some dependences. */
      dep_satisfaction_update(prog, prog->stmts[0]->trans->nrows - 1);
    }
    PLUTO_DEBUG(printf("Trying colouring Scc %d of Size %d with colour %d\n", i,
                       ddg->sccs[i].size, c););

    bool is_successful = false;
    bool is_distributed = false;
    if (options->scc_cluster) {
      bool hybrid_cut =
          options->hybridcut && ddg->sccs[i].has_parallel_hyperplane;
      if (options->fuse == kTypedFuse) {
        /* Case when the previous scc that was coloured was parallel
         * and the current one is sequential. */
        if (!ddg->sccs[i].is_parallel && is_parallel_scc_coloured &&
            prev_scc != -1) {
          if (are_sccs_fused(prog, prev_scc, i)) {
            /* Distribute the loops here. Note that
             * sccs may not be connected at all. However we still
             * need to cut to preserve parallelism. */
            if (ddg_sccs_direct_connected(ddg, prog, prev_scc, i)) {
              cut_between_sccs(prog, ddg, prev_scc, i);
              update_fcg_between_sccs(fcg, prev_scc, i, prog);
            } else {
              PLUTO_DEBUG(printf("Adding Scalar hyperplanes without cut\n"););
              pluto_add_scalar_hyperplanes_between_sccs(prog, prev_scc, i);
            }
          }
        } else if (ddg->sccs[i].is_parallel && !hybrid_cut &&
                   !is_parallel_scc_coloured && prev_scc != -1) {
          if (are_sccs_fused(prog, prev_scc, i)) {
            if (ddg_sccs_direct_connected(ddg, prog, prev_scc, i)) {
              cut_between_sccs(prog, ddg, prev_scc, i);
              update_fcg_between_sccs(fcg, prev_scc, i, prog);
            } else {
              PLUTO_DEBUG(printf("Adding Scalar hyperplanes without cut\n"););
              pluto_add_scalar_hyperplanes_between_sccs(prog, prev_scc, i);
            }
          }
        }
        /* Set that a parallel SCC is being coloured. */
        if (ddg->sccs[i].is_parallel) {
          is_parallel_scc_coloured = true;
        } else {
          is_parallel_scc_coloured = false;
        }
      }
      is_successful = colour_scc_cluster(i, colour, c, prog);
    } else {
      is_successful = colour_scc(i, colour, c, 0, -1, prog);
    }
    /* If colouring fails in the first SCC */
    if (!is_successful) {
      PLUTO_DEBUG(printf("Unable to colour SCC %d\n", i););

      fcg = prog->fcg;
      /* In the case of the first SCC, no inter SCC deps can be satisfied. A
       * permute preventing dependence has prevented colouring. Update the DDG
       * whenever an inter SCC dependence is satisfied. Note that dependences
       * that are satisfied by previous dimensions are updated in the DDG.
       * However, updating the FCG is delayed in order to account for permute
       * preventing dependences. Whenever the colouring fails, one has to update
       * the FCG with respect to the dependences that have already been
       * satisfied along with those satisfied by the cut. */
      if (fcg->to_be_rebuilt == true || i == 0) {
        PLUTO_DEBUG(printf("FCG Before Reconstruction\n"););
        PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj););

        if (options->fuse == kNoFuse) {
          cut_all_sccs(prog, ddg);
        }
        prog->fcg_colour_time += rtclock() - t_start;
        /* Current colour that is being used to colour the fcg is c. */
        if (options->scc_cluster) {
          colour = rebuild_scc_cluster_fcg(prog, colour, c);
          /* Rebuilding the cluster_fcg will update the DDG; hence, the number
           * of SCCs can increase. */
          nsccs = prog->ddg->num_sccs;
          fcg = prog->fcg;

          /* Sccs will be renumbered; hence all sccs have to be revisited. */
          i = -1;
          prev_scc = -1;
          continue;
        } else {
          prog->fcg =
              build_fusion_conflict_graph(prog, colour, fcg->nVertices, c);
        }

        t_start = rtclock();
        prog->fcg->num_coloured_vertices = fcg->num_coloured_vertices;
        /* Need not update the FCG till the next hyperplane is found. */
        prog->fcg->to_be_rebuilt = false;
        graph_free(fcg);
        fcg = prog->fcg;
        PLUTO_DEBUG(printf("[Pluto]: Fcg After reconstruction\n"););
        PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj););
        /* Needed only if it is not the first SCC. */
        if (i != 0) {
          if (options->scc_cluster) {
            is_distributed = colour_scc_cluster(i, colour, c, prog);
          } else {
            is_distributed = colour_scc(i, colour, c, 0, -1, prog);
          }
          if (!is_distributed) {
            /* Colouring was prevented by a fusion preventing dependence.
             * Therefore, cut the DDG, then update the FCG, and then colour. */
            PLUTO_DEBUG(printf("FCG Before Updating\n"););
            PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj););

            if (options->fuse == kNoFuse) {
              cut_all_sccs(prog, ddg);
              update_fcg_between_sccs(fcg, 0, 0, prog);
            } else {
              for (int j = prev_scc; j >= 0; j--) {
                if (ddg_sccs_direct_connected(ddg, prog, j, i)) {

                  PLUTO_DEBUG(
                      printf("[colour_fcg_scc_based]:Cutting between SCC "
                             "%d and %d\n",
                             i, j););
                  cut_between_sccs(prog, ddg, j, i);
                  break;
                }
              }

              update_fcg_between_sccs(fcg, prev_scc, i, prog);
            }
            PLUTO_DEBUG(printf("DDG after Cut\n"););
            PLUTO_DEBUG(pluto_matrix_print(stdout, ddg->adj););
            PLUTO_DEBUG(
                printf("[Pluto] colour_fcg_scc_based: Updating FCG\n"););

            PLUTO_DEBUG(printf("FCG after Updating \n"););
            PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj););
            if (options->scc_cluster) {
              is_distributed = colour_scc_cluster(i, colour, c, prog);
            } else {
              is_distributed = colour_scc(i, colour, c, 0, -1, prog);
            }
          }
        } else {
          /* If the colouring of the first SCC had failed previously. */
          is_distributed = colour_scc(i, colour, c, 0, -1, prog);
        }
      } else {
        PLUTO_DEBUG(printf("FCG Before Updating\n"););
        PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj););
        PLUTO_DEBUG(printf("[Pluto] colour_fcg_scc_based: Updating FCG\n"););
        if (options->fuse == kNoFuse) {
          cut_all_sccs(prog, ddg);
          update_fcg_between_sccs(fcg, 0, 0, prog);
        } else {
          for (int j = prev_scc; j >= 0; j--) {
            if (ddg_sccs_direct_connected(ddg, prog, j, i)) {
              cut_between_sccs(prog, ddg, j, i);
              break;
            }
          }
          update_fcg_between_sccs(fcg, prev_scc, i, prog);
        }
        PLUTO_DEBUG(printf("DDG after Cut\n"););
        PLUTO_DEBUG(pluto_matrix_print(stdout, ddg->adj););
        PLUTO_DEBUG(printf("FCG after Updating \n"););
        PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj););
        if (options->scc_cluster) {
          is_distributed = colour_scc_cluster(i, colour, c, prog);
        } else {
          is_distributed = colour_scc(i, colour, c, 0, -1, prog);
        }
      }
      /* Needed in case of partial satisfaction. */
      if (is_distributed == false) {
        unsigned num_satisfied = pluto_compute_dep_satisfaction_precise(prog);
        PLUTO_DEBUG(printf("Num Deps satisfied with precise check %d\n",
                           num_satisfied););

        PLUTO_DEBUG(pluto_transformations_pretty_print(prog););
        pluto_compute_dep_directions(prog);
        PLUTO_DEBUG(pluto_print_dep_directions(prog););

        prog->fcg_colour_time += rtclock() - t_start;
        prog->fcg =
            build_fusion_conflict_graph(prog, colour, fcg->nVertices, c);

        t_start = rtclock();
        prog->fcg->num_coloured_vertices = fcg->num_coloured_vertices;

        /* Need not update the FCG till the next hyperplane is found. */
        prog->fcg->to_be_rebuilt = false;
        graph_free(fcg);
        fcg = prog->fcg;
        PLUTO_DEBUG(printf("[Pluto]: Fcg After reconstruction\n"););
        PLUTO_DEBUG(pluto_matrix_print(stdout, fcg->adj););
        if (options->scc_cluster) {
          is_distributed = colour_scc_cluster(i, colour, c, prog);
        } else {
          is_distributed = colour_scc(i, colour, c, 0, -1, prog);
        }
      }
      assert(is_distributed == true);
    }

    prog->ddg->sccs[i].is_scc_coloured = true;
    if (options->scc_cluster) {
      fcg->num_coloured_vertices += ddg->sccs[i].max_dim;
    } else {
      fcg->num_coloured_vertices += ddg->sccs[i].size;
    }
    prog->total_coloured_stmts[c - 1] += ddg->sccs[i].size;
    prev_scc = i;
    prog->fcg_colour_time += rtclock() - t_start;
  }
  return colour;
}

/// Resets is_scc_coloured for each scc. This is called after the permutation
/// found at the current level is scaled and shifted, thus enabling colouring at
/// the next level.
static void reset_scc_colouring(Graph *ddg) {
  int nsccs = ddg->num_sccs;

  for (int i = 0; i < nsccs; i++) {
    ddg->sccs[i].is_scc_coloured = false;
  }
  return;
}

/// Routine to find permutable hyperplanes in the FCG based approach. Colouring
/// is done on a per SCC basis. Natural number ordering of the scc ids is used
/// to ensure convexity.
void find_permutable_dimensions_scc_based(int *colour, PlutoProg *prog) {
  unsigned max_colours = prog->nvar;
  Stmt **stmts = prog->stmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  /* For typed and hybrid fusion, these are already initialized based on SCCs
   * that have short dependences. */
  if (options->scc_cluster && options->fuse != kTypedFuse) {
    for (int i = 0; i < prog->ddg->num_sccs; i++) {
      prog->ddg->sccs[i].is_scc_stencil = false;
      prog->ddg->sccs[i].has_parallel_hyperplane = false;
    }
  }

  for (unsigned i = 1; i <= max_colours; i++) {
    PLUTO_DEBUG(printf("Colouring FCG with colour %d\n", i););
    for (int j = 0; j < prog->ddg->num_sccs; j++) {
      prog->ddg->sccs[j].is_scc_coloured = false;
    }
    if (options->lpcolour && !options->scc_cluster) {
      mark_parallel_sccs(colour, prog);
    }
    colour = colour_fcg_scc_based(i, colour, prog);

    double t_start = rtclock();

    unsigned num_coloured_dims = scale_shift_permutations(prog, colour, i - 1);

    prog->fcg_dims_scale_time += rtclock() - t_start;
    if (num_coloured_dims == 0) {
      printf("[Pluto]: Num hyperplanes found: %d\n", prog->num_hyperplanes);
      printf("[Pluto]: This appears to be a bug in Pluto FCG based "
             "auto-transformation.\n");
      printf("[Pluto]: Transformation found so far\n");
      pluto_transformations_pretty_print(prog);
      pluto_print_colours(colour, prog);
      pluto_compute_dep_directions(prog);
      pluto_compute_dep_satisfaction(prog);
      pluto_print_dep_directions(prog);
      assert(0);
    }
    PLUTO_DEBUG(
        printf("[Pluto]: Num hyperplanes found: %d\n", prog->num_hyperplanes););
    prog->scaled_dims[i - 1] = 1;

    prog->coloured_dims += num_coloured_dims;
    t_start = rtclock();
    for (unsigned j = 0; j < num_coloured_dims; j++) {
      dep_satisfaction_update(prog,
                              stmts[0]->trans->nrows - num_coloured_dims + j);
    }

    prog->fcg->to_be_rebuilt = 1;

    /* Recompute the SCCs in the updated DDG */
    Graph *ddg = prog->ddg;

    if (options->lpcolour) {
      for (int j = 0; j < ddg->num_sccs; j++) {
        if (ddg->sccs[j].sol != NULL) {
          free(ddg->sccs[j].sol);
          ddg->sccs[j].sol = NULL;
        }
      }
    }

    /* Do not update ddg or sccs if sccs are clustered. It will be updated
     * when FCG is rebuilt */
    if (!options->scc_cluster) {
      free_scc_vertices(ddg);

      /* You can update the DDG but do not update the FCG. Doing otherwise
       * will remove edges that prevent permutation, which is unsound. */
      ddg_update(ddg, prog);
      PLUTO_DEBUG(printf("DDG after colouring with colour %d\n", i););
      PLUTO_DEBUG(pluto_matrix_print(stdout, ddg->adj););
      PLUTO_DEBUG(
          printf("[Find_permutable_dims_scc_based]: Updating SCCs \n"););
      ddg_compute_scc(prog);
      compute_scc_vertices(ddg);
    } else {
      /* Reset SCC colouring to enable colouring at the next level */
      reset_scc_colouring(ddg);
    }
    PLUTO_DEBUG_MORE(pluto_transformations_pretty_print(prog););
    PLUTO_DEBUG_MORE(pluto_compute_dep_directions(prog););
    PLUTO_DEBUG_MORE(pluto_compute_dep_satisfaction(prog););
    PLUTO_DEBUG_MORE(pluto_print_dep_directions(prog););
  }

  PLUTO_DEBUG(printf("[Pluto] Colouring Successful\n"););
  PLUTO_DEBUG(pluto_print_colours(colour, prog););

  free(colour);
  pluto_matrix_free(par_preventing_adj_mat);
  par_preventing_adj_mat = NULL;
  pluto_matrix_free(dep_dist_mat);
  dep_dist_mat = NULL;
  for (int i = 0; i < prog->ddg->num_sccs; i++) {
    free(prog->ddg->sccs[i].vertices);
  }
  return;
}

/*************************** Scaling Routines ******************/

/// Set the lower bounds for statements that are coloured with colour c. These
/// are used to find the scaling and shifting factors. When the vertices of the
/// FCG are clustered, the lower bound of the dimensions of all statements in
/// the SCC is set to 1 if and only if the corresponding vertex of the FCG is
/// coloured with colour c.
static void add_coeff_constraints_from_scc_clustered_fcg_colouring(
    PlutoConstraints *coeffcst, int *colour, int c, PlutoProg *prog) {
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  Graph *ddg = prog->ddg;
  int num_sccs = ddg->num_sccs;
  Scc *sccs = ddg->sccs;
  Stmt **stmts = prog->stmts;
  unsigned scc_offset = 0;

  for (int j = 0; j < num_sccs; j++) {
    /* If the SCC's dimensionality is less than c, then all vertices
     * of this SCC are coloured. Hence, set the lower bound of the
     * transformation coefficients of this SCC to zero. */
    if (sccs[j].max_dim < c) {
      for (unsigned i = 0; i < sccs[j].size; i++) {
        unsigned stmt_id = sccs[j].vertices[i];
        for (unsigned k = 0; k < sccs[j].max_dim; k++) {
          if (stmts[stmt_id]->is_orig_loop[k]) {
            pluto_constraints_add_lb(coeffcst,
                                     npar + 1 + stmt_id * (nvar + 1) + k, 0);
          } else {
            pluto_constraints_add_equality(coeffcst);
            coeffcst->val[coeffcst->nrows - 1]
                         [npar + 1 + stmt_id * (nvar + 1) + k] = 1;
          }
        }
      }
      scc_offset += sccs[j].max_dim;
      continue;
    }
    for (unsigned i = 0; i < sccs[j].size; i++) {
      unsigned stmt_id = sccs[j].vertices[i];
      for (unsigned k = 0; k < sccs[j].max_dim; k++) {
        if (colour[scc_offset + k] == c && stmts[stmt_id]->is_orig_loop[k]) {
          pluto_constraints_add_lb(coeffcst,
                                   npar + 1 + stmt_id * (nvar + 1) + k, 1);
        } else {
          pluto_constraints_add_equality(coeffcst);
          coeffcst
              ->val[coeffcst->nrows - 1][npar + 1 + stmt_id * (nvar + 1) + k] =
              1;
        }
      }
    }
    scc_offset += sccs[j].max_dim;
  }
}

/// Set the lower bounds for statements that are coloured with colour c. These
/// are used to find the scaling and shifting factors.
static void add_coeff_constraints_from_fcg_colouring(PlutoConstraints *coeffcst,
                                                     int *colour, int c,
                                                     PlutoProg *prog) {
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  unsigned nstmts = prog->nstmts;
  Stmt **stmts = prog->stmts;
  unsigned stmt_offset = 0;

  for (unsigned j = 0; j < nstmts; j++) {
    /* If a statement's dimensionality is less than c, then all
     * dimensions of this statement are coloured. Hence set the
     * lower bound of the transformation coefficients of this
     * statement to zero. */
    if (stmts[j]->dim_orig < c) {
      for (unsigned k = 0; k < stmts[j]->dim_orig; k++) {
        pluto_constraints_add_lb(coeffcst, npar + 1 + j * (nvar + 1) + k, 0);
      }
      stmt_offset += stmts[j]->dim_orig;
      continue;
    }
    for (unsigned k = 0; k < nvar; k++) {
      if (stmts[j]->is_orig_loop[k] && colour[stmt_offset + k] == c) {
        pluto_constraints_add_lb(coeffcst, npar + 1 + j * (nvar + 1) + k, 1);
      } else {
        pluto_constraints_add_equality(coeffcst);
        coeffcst->val[coeffcst->nrows - 1][npar + 1 + j * (nvar + 1) + k] = 1;
      }
    }
    stmt_offset += stmts[j]->dim_orig;
  }
}

/// Once the permutation is found, it finds the scaling and shifting factors for
/// the permutation. Scales the dimensions with colour c+1. Returns 1 if scaling
/// was successful. Else returns 0.
static int scale_shift_permutations(PlutoProg *prog, int *colour, int c) {
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  unsigned nstmts = prog->nstmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  PlutoConstraints *basecst = get_permutability_constraints(prog);
  assert(basecst->ncols == CST_WIDTH);

  PlutoConstraints *boundcst = get_coeff_bounding_constraints(prog);
  unsigned nrows = basecst->nrows + boundcst->nrows + (nstmts * nvar);
  PlutoConstraints *coeffcst =
      pluto_constraints_alloc(nrows, basecst->ncols, context);
  coeffcst->nrows = 0;
  coeffcst->ncols = basecst->ncols;
  assert(coeffcst->ncols == CST_WIDTH);

  PLUTO_DEBUG(printf("Num stmts coloured with colour %d: %d\n", c + 1,
                     prog->total_coloured_stmts[c]););

  if (prog->total_coloured_stmts[c] != nstmts) {
    PLUTO_DEBUG(printf("Not all statements have been coloured\n"););
    pluto_constraints_free(boundcst);
    pluto_constraints_free(coeffcst);
    return 0;
  }

  coeffcst = pluto_constraints_copy(coeffcst, boundcst);
  pluto_constraints_free(boundcst);

  /* The permutation to be scaled and shifted at the current level is coloured
   * with colour c+1. */
  unsigned select = c + 1;
  PLUTO_DEBUG(
      printf("[pluto] Finding Scaling factors for colour %d\n", select););

  /* Add CST_WIDTH number of cols and set appropriate constraints to 1 and set
   * the rest to 0. These redundant cols are then removed. */

  if (options->scc_cluster) {
    add_coeff_constraints_from_scc_clustered_fcg_colouring(coeffcst, colour,
                                                           select, prog);
  } else {
    add_coeff_constraints_from_fcg_colouring(coeffcst, colour, select, prog);
  }
  coeffcst = pluto_constraints_add(coeffcst, basecst);

  /* Solve the constraints to find the hyperplane at this level. */
  double t_start = rtclock();

  int64_t *sol = pluto_prog_constraints_lexmin(coeffcst, prog);

  if (sol != NULL) {
    PLUTO_DEBUG(printf("[pluto] Found a hyperplane\n"));
    pluto_add_hyperplane_from_ilp_solution(sol, prog);
    prog->scaling_cst_sol_time += rtclock() - t_start;
    free(sol);
    PLUTO_DEBUG(
        pluto_transformation_print_level(prog, prog->num_hyperplanes - 1););
    pluto_constraints_free(coeffcst);
    return 1;
  } else {
    printf("[pluto] No Hyperplane found\n");
    if (options->delayed_cut) {
      coeffcst->nrows = coeffcst->nrows - basecst->nrows;
      cut_smart(prog, prog->ddg);
      basecst = get_permutability_constraints(prog);
      coeffcst = pluto_constraints_add(coeffcst, basecst);
      sol = pluto_prog_constraints_lexmin(coeffcst, prog);
      if (sol != NULL) {
        pluto_add_hyperplane_from_ilp_solution(sol, prog);
        prog->scaling_cst_sol_time += rtclock() - t_start;
        free(sol);
        PLUTO_DEBUG(
            pluto_transformation_print_level(prog, prog->num_hyperplanes - 1););
        pluto_constraints_free(coeffcst);
        return 1;
      }
    }
    pluto_constraints_free(coeffcst);
    prog->scaling_cst_sol_time += rtclock() - t_start;
    return 0;
  }
}

/**** Routines that introduce loop skewing after loop permutations, loop scaling
 * and loop shifting transformations have been found. ****/

/// Marks the outermost loop dimension, from 'level' on, along which the
/// dependence may have a negative component in dims_with_neg_components.
/// Returns true if there is such a dimension.
static bool get_negative_components(Dep *dep, bool *dims_with_neg_components,
                                    PlutoProg *prog, unsigned level) {
  HyperplaneProperties *hProps = prog->hProps;
  bool has_negative_comp = false;
  unsigned loop_dims = 0;
  for (unsigned i = 0; i < prog->num_hyperplanes; i++) {
    if (hProps[i].type == H_SCALAR && i < level) {
      continue;
    }
    if (hProps[i].type == H_LOOP && i < level) {
      loop_dims++;
      continue;
    }
    if (hProps[i].type == H_SCALAR && i >= level) {
      continue;
    }
    if (dep->dirvec[i] == DEP_MINUS || dep->dirvec[i] == DEP_STAR) {
      dims_with_neg_components[loop_dims] = 1;
      has_negative_comp = true;
      break;
    }
    loop_dims++;
  }
  return has_negative_comp;
}

/// Returns a boolean array in which the values that are set represent the
/// dimensions of the current SCC that have to be skewed in order to make the
/// loop nest tileable.
static bool *dims_to_be_skewed(PlutoProg *prog, int scc_id,
                               bool *tile_preventing_deps, unsigned level) {
  unsigned nvar = prog->nvar;
  unsigned ndeps = prog->ndeps;
  Stmt **stmts = prog->stmts;
  PlutoOptions *options = prog->context->options;

  bool *dims_with_neg_components = (bool *)malloc(nvar * sizeof(bool));
  bzero(dims_with_neg_components, nvar * sizeof(bool));

  /* For each dep, find whether it is satisfied by a cut or a loop. */
  for (unsigned i = 0; i < ndeps; i++) {
    Dep *dep = prog->deps[i];
    if (!options->rar && IS_RAR(dep->type))
      continue;
    if (!(stmts[dep->src]->scc_id == scc_id) ||
        !(stmts[dep->dest]->scc_id == scc_id))
      continue;

    if (dep_is_satisfied(dep)) {
      if (get_negative_components(dep, dims_with_neg_components, prog, level)) {
        tile_preventing_deps[i] = 1;
      }
    }
  }
  return dims_with_neg_components;
}

/// Returns the dimensions that satisfy the tiling preventing dependences.
static bool *get_dep_satisfaction_dims(PlutoProg *prog,
                                       bool *tile_preventing_deps) {
  bool *sat_dim = (bool *)malloc(prog->nvar * sizeof(bool));
  bzero(sat_dim, (prog->nvar) * sizeof(bool));
  unsigned ndeps = prog->ndeps;
  HyperplaneProperties *hProps = prog->hProps;

  for (unsigned i = 0; i < ndeps; i++) {
    Dep *dep = prog->deps[i];
    unsigned loop_dims = 0;
    if (!tile_preventing_deps[i]) {
      continue;
    }
    for (unsigned j = 0; j < prog->num_hyperplanes; j++) {
      if (j == dep->satisfaction_level) {
        sat_dim[loop_dims] = 1;
        break;
      } else if (hProps[j].type == H_LOOP) {
        loop_dims++;
      }
    }
  }
  return sat_dim;
}

/// Returns skewing constraints. The lower bounds of the dimensions that satisfy
/// tiling preventing dependences are set to 1.
static PlutoConstraints *get_skewing_constraints(bool *src_dims,
                                                 bool *skew_dims, int scc_id,
                                                 PlutoProg *prog,
                                                 unsigned level,
                                                 PlutoConstraints *skewCst) {
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  unsigned nstmts = prog->nstmts;
  Stmt **stmts = prog->stmts;

  assert(skewCst->ncols == CST_WIDTH);

  unsigned outer_skew_dim = 0;
  for (unsigned i = 0; i < nvar; i++) {
    if (skew_dims[outer_skew_dim])
      break;
    outer_skew_dim++;
  }

  for (unsigned i = 0; i < nstmts; i++) {
    /* If all linearly independent hyperplanes have already been found, then set
     * the lower bound of every transformation coefficient to 0. */
    if (outer_skew_dim >= stmts[i]->dim_orig && stmts[i]->scc_id == scc_id) {
      for (unsigned j = 0; j < stmts[i]->dim_orig; j++) {
        pluto_constraints_add_lb(skewCst, npar + 1 + i * (nvar + 1) + j, 0);
      }
      /* Lower bound for constant shift. */
      pluto_constraints_add_lb(skewCst, npar + 1 + i * (nvar + 1) + nvar, 0);
      continue;
    }

    for (unsigned j = 0; j < stmts[i]->dim_orig; j++) {
      if (src_dims[j] && stmts[i]->scc_id == scc_id) {
        pluto_constraints_add_lb(skewCst, npar + 1 + i * (nvar + 1) + j, 1);
      } else {
        pluto_constraints_add_equality(skewCst);
        skewCst->val[skewCst->nrows - 1][npar + 1 + i * (nvar + 1) + j] = 1;
        /* Set the value of the current coeff to the one that has already been
         * found. */
        skewCst->val[skewCst->nrows - 1][CST_WIDTH - 1] =
            -stmts[i]->trans->val[level][j];
      }
    }
    /* Lower bound for constant shift. */
    pluto_constraints_add_lb(skewCst, npar + 1 + i * (nvar + 1) + nvar, 0);
  }
  return skewCst;
}

/// The levels at which tiling preventing dependences were satisfied are given
/// by src_dims. The routine returns the dimension corresponding to the
/// outermost level in src_dims.
static int get_outermost_sat_level(int scc_id, bool *src_dims,
                                   PlutoProg *prog) {
  unsigned max_dim = prog->ddg->sccs[scc_id].max_dim;
  for (unsigned i = 0, j = 0; i < prog->num_hyperplanes && j < max_dim; i++) {
    if (prog->hProps[i].type == H_LOOP) {
      if (src_dims[j])
        return i;
      j++;
    }
  }
  return -1;
}

/// The routine swaps the rows of the transformation matrices at levels
/// par_level and level for all statements of the given connected component.
static void swap_trans_for_cc(int par_level, int level, int cc_id,
                              PlutoProg *prog) {
  assert(par_level < level);
  assert(prog->hProps[par_level].type == H_LOOP);
  assert(prog->hProps[level].type == H_LOOP);
  unsigned nstmts = prog->nstmts;
  Stmt **stmts = prog->stmts;
  for (unsigned i = 0; i < nstmts; i++) {
    if (stmts[i]->cc_id != cc_id)
      continue;
    pluto_matrix_interchange_rows(stmts[i]->trans, par_level, level);
  }
  return;
}

/// Introduce loop skewing transformations if necessary. Returns true if a skew
/// was introduced at some level for some SCC.
bool introduce_skew(PlutoProg *prog) {
  unsigned nvar = prog->nvar;
  unsigned npar = prog->npar;
  unsigned nstmts = prog->nstmts;
  Stmt **stmts = prog->stmts;
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  /* If there is at most one hyperplane, then there is no need to skew */
  if (prog->num_hyperplanes <= 1) {
    return false;
  }
  assert(prog->hProps != NULL);
  HyperplaneProperties *hProps = prog->hProps;

  if (!options->silent) {
    printf("[pluto] Looking for tileability with loop skewing\n");
  }

  double tstart = rtclock();
  pluto_compute_dep_directions(prog);

  pluto_dep_satisfaction_reset(prog);

  Graph *newDDG = ddg_create(prog);
  Graph *orig_ddg = prog->ddg;
  prog->ddg = newDDG;

  bool tile_preventing_deps[prog->ndeps];
  for (unsigned i = 0; i < prog->ndeps; i++) {
    tile_preventing_deps[i] = 0;
  }

  unsigned initial_cuts = 0;
  unsigned level = 0;
  for (; level < prog->num_hyperplanes; level++) {
    if (hProps[level].type == H_LOOP) {
      break;
    }
    initial_cuts++;
    dep_satisfaction_update(prog, level);
  }

  /* Needed to handle the case when there are no loops */
  if (initial_cuts == prog->num_hyperplanes) {
    prog->ddg = orig_ddg;
    graph_free(newDDG);
    prog->skew_time += rtclock() - tstart;
    return false;
  }
  ddg_update(newDDG, prog);

  assert(level == initial_cuts);
  ddg_compute_scc(prog);
  Scc *sccs = newDDG->sccs;
  int num_sccs = newDDG->num_sccs;

  ddg_compute_cc(prog);
  int num_ccs = prog->ddg->num_ccs;
  PlutoConstraints **cc_permute_constraints =
      (PlutoConstraints **)malloc(num_ccs * sizeof(PlutoConstraints *));
  unsigned nrows = 0;
  for (int i = 0; i < num_ccs; i++) {
    cc_permute_constraints[i] = get_cc_permutability_constraints(i, prog);
    if (!cc_permute_constraints[i])
      continue;

    if (cc_permute_constraints[i]->nrows > nrows) {
      nrows = cc_permute_constraints[i]->nrows;
    }
  }

  nrows += nstmts * (nvar + 1);
  PlutoConstraints *skewingCst =
      pluto_constraints_alloc(nrows, CST_WIDTH, context);
  skewingCst->nrows = 0;
  skewingCst->ncols = CST_WIDTH;

  compute_scc_vertices(prog->ddg);

  dep_satisfaction_update(prog, level);

  bool *skew_dims = NULL;
  bool *src_dims = NULL;
  bool is_skew_introduced = false;
  for (int i = 0; i < num_sccs; i++) {
    PLUTO_DEBUG(printf("Looking for skews in SCC %d \n", i););
    /* If there are no dependences for this cc, then no skewing is required. */
    int cc_id = newDDG->vertices[sccs[i].vertices[0]].cc_id;
    if (cc_permute_constraints[cc_id] == NULL) {
      continue;
    }
    skew_dims = dims_to_be_skewed(prog, i, tile_preventing_deps, level);
    src_dims = get_dep_satisfaction_dims(prog, tile_preventing_deps);
    level++;

    for (; level < prog->num_hyperplanes; level++) {
      if (hProps[level].type != H_LOOP) {
        continue;
      }

      unsigned skew_dim = 0;
      unsigned j = initial_cuts;
      for (; j < prog->num_hyperplanes; j++) {
        if (prog->hProps[j].type == H_LOOP && skew_dims[skew_dim] == 1) {
          level = j;
          break;
        } else if (prog->hProps[j].type == H_LOOP) {
          skew_dim++;
        }
      }

      /* Skewing has to be done at level j+1 */
      if (j == prog->num_hyperplanes) {
        break;
      }

      skewingCst->nrows = 0;
      skewingCst =
          pluto_constraints_add(skewingCst, cc_permute_constraints[cc_id]);
      get_skewing_constraints(src_dims, skew_dims, i, prog, level, skewingCst);

      int64_t *sol = pluto_prog_constraints_lexmin(skewingCst, prog);

      if (!sol) {
        /* The loop nest is not tileable. */
        break;
      }

      /* Set appropriate coeffs in the transformation matrix. */
      for (unsigned j = 0; j < nstmts; j++) {
        unsigned stmt_offset = npar + 1 + j * (nvar + 1);
        for (unsigned k = 0; k < nvar; k++) {
          stmts[j]->trans->val[level][k] = sol[stmt_offset + k];
        }
        /* No parametric shifts. */
        for (unsigned k = nvar; k < nvar + npar; k++) {
          stmts[j]->trans->val[level][k] = 0;
        }
        /* constant shift. */
        stmts[j]->trans->val[level][nvar + npar] = sol[stmt_offset + nvar];
        /* Update hyperplane type. A scalar hyperplane for a statement S can
         * become a loop hyperplane in cases where m_S linearly independent
         * dimensions have already been found till level 'level - 1'. */
        stmts[j]->hyp_types[level] =
            pluto_is_hyperplane_scalar(stmts[j], level) ? H_SCALAR : H_LOOP;
      }
      /* If skewing results in a parallel hyperplane, then swap this hyperplane
       * with the one that satisfied dependences at the outer level. */
      if (is_ilp_solution_parallel(sol, npar)) {
        int par_level = get_outermost_sat_level(i, src_dims, prog);
        swap_trans_for_cc(par_level, level, cc_id, prog);
      }
      free(sol);
      is_skew_introduced = true;

      dep_satisfaction_update(prog, level);
      pluto_compute_dep_directions(prog);

      free(skew_dims);
      skew_dims = NULL;

      if (level >= prog->num_hyperplanes - 1) {
        continue;
      }

      skew_dims = dims_to_be_skewed(prog, i, tile_preventing_deps, level + 1);
      free(src_dims);
      src_dims = get_dep_satisfaction_dims(prog, tile_preventing_deps);
    }
    free(skew_dims);
    free(src_dims);
    level = initial_cuts;
  }

  pluto_constraints_free(skewingCst);
  for (int i = 0; i < num_ccs; i++) {
    pluto_constraints_free(cc_permute_constraints[i]);
  }
  free(cc_permute_constraints);
  for (int i = 0; i < num_sccs; i++) {
    free(sccs[i].vertices);
  }
  prog->ddg = orig_ddg;
  graph_free(newDDG);
  prog->skew_time += rtclock() - tstart;
  return is_skew_introduced;
}
#endif // GLPK || GUROBI
