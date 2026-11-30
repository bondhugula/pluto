/******************************************************************************
 *               libpluto -  A library version of Pluto                       *
 ******************************************************************************
 *                                                                            *
 * Copyright (C) 2012 Uday Bondhugula                                         *
 *                                                                            *
 * This software is available under the MIT license. Please see LICENSE in    *
 * the top-level directory for details.                                       *
 *                                                                            *
 * This file is part of libpluto.                                             *
 */
#include <assert.h>
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>

#include "isl/ctx.h"
#include "isl/id.h"
#include "isl/map.h"
#include "isl/printer.h"
#include "isl/set.h"
#include "isl/space.h"
#include "isl/union_map.h"
#include "isl/union_set.h"

#include "constraints.h"
#include "math_support.h"
#include "pluto/matrix.h"
#include "pluto/osl_pluto.h"
#include "pluto/pluto.h"
#include "pluto/pluto_internal.h"
#include "pluto/program.h"

static double rtclock() {
  struct timeval Tp;
  int stat = gettimeofday(&Tp, NULL);
  if (stat != 0)
    printf("Error return from gettimeofday: %d", stat);
  return (Tp.tv_sec + Tp.tv_usec * 1.0e-6);
}

/// Validate the options of `context' at a libpluto entry point. Returns false
/// (after reporting it unless silent) if they are inconsistent.
static bool libpluto_options_validate(PlutoContext *context) {
  if (pluto_options_validate(context->options))
    return true;
  if (!context->options->silent) {
    printf("[libpluto] invalid options, returning NULL\n");
  }
  return false;
}

/// Run Pluto on the supplied PlutoProg. Options are expected to have been
/// validated by the caller (see pluto_options_validate). Returns non-zero if
/// the auto-transformation failed; Pluto then falls back to the original
/// (identity) transformation and the rest of the pipeline is still run on it.
int pluto_schedule_prog(PlutoProg *prog) {
  // Set global var for rest of Pluto.
  PlutoOptions *options = prog->context->options;
  int failed = 0;

  unsigned dim_sum = 0;
  for (unsigned i = 0; i < prog->nstmts; i++) {
    dim_sum += prog->stmts[i]->dim;
  }

  if (!options->silent) {
    fprintf(stdout, "[Pluto] Number of statements: %d\n", prog->nstmts);
    fprintf(stdout, "[Pluto] Total number of loops: %u\n", dim_sum);
    fprintf(stdout, "[Pluto] Number of deps: %d\n", prog->ndeps);
    fprintf(stdout, "[Pluto] Maximum domain dimensionality: %d\n", prog->nvar);
    fprintf(stdout, "[Pluto] Number of parameters: %d\n", prog->npar);
  }

  if (options->iss) {
    pluto_iss_dep(prog);
  }

  double t_start = rtclock();
  /* Auto transformation */
  if (!options->identity) {
    failed = pluto_auto_transform(prog);
  }
  prog->auto_transform_time = rtclock() - t_start;

  pluto_compute_dep_directions(prog);
  pluto_compute_dep_satisfaction(prog);

  if (!options->silent) {
    fprintf(stdout,
            "[Pluto] Affine transformations [<iter coeff's> <const>]\n\n");
    /* Print out transformations */
    pluto_transformations_pretty_print(prog);
  }

  if (options->tile) {
    pluto_tile(prog);
  } else {
    if (options->intratileopt) {
      pluto_intra_tile_optimize(prog, 0);
    }
  }

  if (options->parallel && !options->tile && !options->identity) {
    /* Obtain wavefront/pipelined parallelization by skewing if
     * necessary */
    unsigned nbands;
    Band **bands;
    pluto_compute_dep_satisfaction(prog);
    bands = pluto_get_outermost_permutable_bands(prog, &nbands);
    bool retval = pluto_create_tile_schedule(prog, bands, nbands);
    pluto_bands_free(bands, nbands);

    /* If the user hasn't supplied --tile and there is only pipelined
     * parallelism, we will warn the user */
    if (retval) {
      printf("[pluto] WARNING: pipelined parallelism exists and --tile is not "
             "used.\n");
      printf("[pluto] WARNING: use --tile for better parallelization \n");
      fprintf(stdout, "[pluto] After skewing:\n");
      pluto_transformations_pretty_print(prog);
    }
  }

  if (options->parallel && !options->silent) {
    unsigned nploops;
    Ploop **ploops = pluto_get_dom_parallel_loops(prog, &nploops);
    printf("[pluto_mark_parallel] %d parallel loops\n", nploops);
    pluto_loops_print(ploops, nploops);
    printf("\n");
    pluto_loops_free(ploops, nploops);
  }

  return failed;
}

/* Temporary data structure used inside extract_basic_set.
 *
 * stmts points to the array of Stmts being constructed
 * index is the index of the next stmt in the array
 */
struct pluto_extra_stmt_info {
  Stmt **stmts;
  unsigned index;
  PlutoContext *context;
};

static isl_stat extract_basic_set(__isl_take isl_basic_set *bset, void *user) {
  struct pluto_extra_stmt_info *info = (struct pluto_extra_stmt_info *)user;

  Stmt **stmts = info->stmts;
  Stmt *stmt = stmts[info->index];

  PlutoConstraints *bcst =
      isl_basic_set_to_pluto_constraints(bset, info->context);
  if (stmt->domain) {
    stmt->domain = pluto_constraints_unionize_simple(stmt->domain, bcst);
    pluto_constraints_free(bcst);
  } else {
    stmt->domain = bcst;
  }

  isl_basic_set_free(bset);
  return isl_stat_ok;
}

struct pluto_stmt_context_info {
  Stmt **stmts;
  PlutoContext *context;
};

// Used by libpluto interface. Expects stmts[idx] to have been initialized to
// NULL.
static isl_stat extract_stmt(__isl_take isl_set *set, void *user) {
  struct pluto_stmt_context_info *info = (struct pluto_stmt_context_info *)user;
  Stmt **stmts = info->stmts;
  int dim = isl_set_dim(set, isl_dim_all);
  int npar = isl_set_dim(set, isl_dim_param);
  PlutoMatrix *trans = pluto_matrix_alloc(dim - npar, dim + 1, info->context);
  pluto_matrix_set(trans, 0);
  trans->nrows = 0;

  /* A statement's domain (isl_set) should be named S_%d */
  const char *name = isl_set_get_tuple_name(set);
  assert(name);
  assert(strlen(name) >= 3);
  assert(name[0] == 'S');
  assert(name[1] == '_');
  assert(isdigit(name[2]));
  unsigned id = atoi(isl_set_get_tuple_name(set) + 2);

  assert(stmts[id] == NULL && "stmt already initialized - repeated domain?");

  stmts[id] = pluto_stmt_alloc(dim - npar, NULL, trans);

  Stmt *stmt = stmts[id];
  stmt->type = ORIG;
  stmt->id = id;

  for (unsigned i = 0; i < stmt->dim; i++) {
    char *iter = (char *)malloc(13);
    sprintf(iter, "i%d", i);
    stmt->iterators[i] = iter;
  }

  struct pluto_extra_stmt_info e_info = {stmts, id, info->context};
  isl_stat r = isl_set_foreach_basic_set(set, &extract_basic_set, &e_info);

  pluto_constraints_set_names_range(stmt->domain, stmt->iterators, 0, 0,
                                    stmt->dim);

  for (int i = 0; i < npar; i++) {
    char *param = (char *)malloc(13);
    sprintf(param, "p%d", i);
    stmt->domain->names[stmt->dim + i] = param;
  }

  pluto_matrix_free(trans);

  for (unsigned j = 0; j < stmt->dim; j++) {
    stmt->is_orig_loop[j] = true;
  }

  isl_set_free(set);

  return r;
}

/* Used by libpluto interface */
static void extract_stmts(__isl_keep isl_union_set *domains, PlutoProg *prog) {
  prog->nstmts = isl_union_set_n_set(domains);

  if (prog->nstmts > 0) {
    prog->stmts = (Stmt **)malloc(prog->nstmts * sizeof(Stmt *));
  } else {
    prog->stmts = NULL;
  }

  for (unsigned i = 0; i < prog->nstmts; i++) {
    prog->stmts[i] = NULL;
  }

  struct pluto_stmt_context_info info = {prog->stmts, prog->context};

  isl_union_set_foreach_set(domains, &extract_stmt, &info);

  for (unsigned i = 0; i < prog->nstmts; i++)
    assert(prog->stmts[i] && "statement extraction failed; invalid domains?");
}

/*
 * Pluto tiling modifies the domain; move the information from the
 * domain to the schedules (inequalities will be added to the schedules).
 * Polly for LLVM expects domains to remain unchanged
 * (space/dimensionality-wise)
 */
static PlutoConstraints *normalize_domain_schedule(Stmt *stmt,
                                                   PlutoProg *prog) {
  PlutoConstraints *sched = pluto_stmt_get_schedule(stmt);

  PlutoConstraints *domain = stmt->domain;
  unsigned snodes = stmt->dim - stmt->dim_orig;

  while (domain != NULL) {
    unsigned del = 0;
    unsigned nrows = domain->nrows;
    for (unsigned r = 0; r < nrows; r++) {
      unsigned c;
      for (c = 0; c < snodes; c++) {
        if (domain->val[r - del][c] != 0)
          break;
      }
      if (c < snodes) {
        PlutoConstraints *cut = pluto_constraints_select_row(domain, r - del);
        for (unsigned j = 0; j < stmt->trans->nrows; j++) {
          pluto_constraints_add_dim(cut, 0, NULL);
        }
        pluto_constraints_add(sched, cut);
        pluto_constraints_free(cut);
        pluto_constraints_remove_row(domain, r - del);
        del++;
      }
    }
    domain = domain->next;
  }

  for (unsigned c = 0; c < snodes; c++) {
    pluto_stmt_remove_dim(stmt, 0, prog);
  }
  return sched;
}

// Helper structure for callback.
struct stmt_acc_info {
  unsigned stmtId;
  isl_union_map **reads_or_writes;
};

// Callback to extract a specific statement's accesses.
static isl_stat stmt_filter(__isl_take isl_map *map, void *user) {
  const char *name = isl_map_get_tuple_name(map, isl_dim_in);
  if (atoi(name + 2) == ((struct stmt_acc_info *)user)->stmtId) {
    isl_union_map **reads_or_writes =
        ((struct stmt_acc_info *)user)->reads_or_writes;
    *reads_or_writes =
        isl_union_map_union(*reads_or_writes, isl_union_map_from_map(map));
    return isl_stat_ok;
  }
  isl_map_free(map);
  return isl_stat_ok;
}

/// Get schedules in ISL format from PlutoProg's transformations.
// TODO: remove the need for the isl_space argument.
static __isl_give isl_union_map *
pluto_schedules_to_isl(PlutoProg *prog, __isl_take isl_space *space,
                       isl_ctx *ctx) {
  /* Construct isl_union_map for pluto schedules */
  isl_union_map *schedules = isl_union_map_empty(isl_space_copy(space));
  for (unsigned i = 0; i < prog->nstmts; i++) {
    Stmt *stmt = prog->stmts[i];
    PlutoConstraints *sched = normalize_domain_schedule(stmt, prog);

    isl_basic_map *bmap = isl_basic_map_from_pluto_constraints(
        ctx, sched, sched->ncols - stmt->trans->nrows - prog->npar - 1,
        stmt->trans->nrows, prog->npar);
    bmap = isl_basic_map_project_out(bmap, isl_dim_in, 0,
                                     sched->ncols - stmt->trans->nrows -
                                         stmt->domain->ncols);
    char name[20];
    snprintf(name, sizeof(name), "S_%d", i);
    isl_map *map = isl_map_from_basic_map(bmap);

    /* Copy ids of the original parameter dimensions */
    for (int j = 0, e = isl_space_dim(space, isl_dim_param); j < e; j++) {
      isl_id *id = isl_space_get_dim_id(space, isl_dim_param, j);
      map = isl_map_set_dim_id(map, isl_dim_param, j, id);
    }

    map = isl_map_set_tuple_name(map, isl_dim_in, name);
    schedules = isl_union_map_union(schedules, isl_union_map_from_map(map));

    pluto_constraints_free(sched);
  }
  isl_space_free(space);
  return schedules;
}

/// Construct PlutoProg given domains and dependences in ISL structures.
/// `reads' and `writes' are optional. PlutoAccesses are constructed when they
/// are not set to NULL.
static PlutoProg *pluto_prog_from_isl_domains_dependences(
    __isl_take isl_union_set *domains, __isl_take isl_union_map *dependences,
    __isl_take isl_union_map *reads, __isl_take isl_union_map *writes,
    PlutoContext *context) {
  PlutoProg *prog = pluto_prog_alloc(context);

  prog->nvar = 0;

  extract_stmts(domains, prog);
  isl_union_set_free(domains);

  for (unsigned i = 0; i < prog->nstmts; i++) {
    prog->nvar = PLMAX(prog->nvar, prog->stmts[i]->dim);
  }

  if (prog->nstmts > 0) {
    Stmt *stmt = prog->stmts[0];
    prog->npar = stmt->domain->ncols - stmt->dim - 1;
    prog->params = (char **)malloc(sizeof(char *) * prog->npar);
  } else {
    prog->npar = 0;
  }

  for (unsigned i = 0; i < prog->npar; i++) {
    char *param = (char *)malloc(13);
    sprintf(param, "p%d", i);
    prog->params[i] = param;
  }

  // Extract access functions.
  if (reads && writes) {
    for (unsigned i = 0; i < prog->nstmts; ++i) {
      // Extract this statement's reads and writes from 'reads' and 'writes'.
      isl_union_map *reads_s =
          isl_union_map_empty(isl_union_map_get_space(reads));
      isl_union_map *writes_s =
          isl_union_map_empty(isl_union_map_get_space(writes));
      struct stmt_acc_info r_info = {i, &reads_s};
      struct stmt_acc_info w_info = {i, &writes_s};
      isl_union_map_foreach_map(reads, stmt_filter, &r_info);
      isl_union_map_foreach_map(writes, stmt_filter, &w_info);

      // Extract and populate into statements.
      extract_accesses_for_pluto_stmt(prog->stmts[i], reads_s, writes_s,
                                      context);

      isl_union_map_free(reads_s);
      isl_union_map_free(writes_s);
    }
  }
  isl_union_map_free(reads);
  isl_union_map_free(writes);

  prog->ndeps = 0;
  isl_union_map_foreach_map(dependences, &isl_map_count, &prog->ndeps);

  prog->deps = (Dep **)malloc(prog->ndeps * sizeof(Dep *));
  for (unsigned i = 0; i < prog->ndeps; i++) {
    prog->deps[i] = pluto_dep_alloc();
  }
  extract_deps_from_isl_union_map(dependences, prog->deps, 0, prog->stmts,
                                  PLUTO_DEP_RAW, prog->context);
  isl_union_map_free(dependences);

  return prog;
}

/// Run the Pluto transformation algorithm on the provided domains and
/// dependences. Read and write accesses can be optionally provided (NULL
/// otherwise); if they are provided, they are exploited for certain late
/// transformations (for intra-tile optimization in particular). Returns the
/// schedules as an isl_union_map, ownership of which is with the caller.
__isl_give isl_union_map *pluto_transform(__isl_take isl_union_set *domains,
                                          __isl_take isl_union_map *dependences,
                                          __isl_take isl_union_map *reads,
                                          __isl_take isl_union_map *writes,
                                          PlutoContext *context) {
  if (!libpluto_options_validate(context)) {
    isl_union_set_free(domains);
    isl_union_map_free(dependences);
    isl_union_map_free(reads);
    isl_union_map_free(writes);
    return NULL;
  }

  isl_ctx *ctx = isl_union_set_get_ctx(domains);
  isl_space *space = isl_union_set_get_space(domains);

  PlutoProg *prog = pluto_prog_from_isl_domains_dependences(
      domains, dependences, reads, writes, context);

  PLUTO_DEBUG_MORE(printf("Extracted PlutoProg\n"));
  PLUTO_DEBUG_MORE(pluto_prog_print(stdout, prog));

  int retval = pluto_schedule_prog(prog);

  if (retval) {
    /* Failure */
    pluto_prog_free(prog);
    isl_space_free(space);

    if (!context->options->silent) {
      printf("[libpluto] failure, returning NULL schedules\n");
    }
    return NULL;
  }

  isl_union_map *schedules = pluto_schedules_to_isl(prog, space, ctx);

  pluto_prog_free(prog);

  return schedules;
}

/// Use the Pluto transformation algorithm on the domains cum schedules provided
/// in `schedules' and with the read and write access relations provided in
/// `reads' and `writes' respectively. Returns the schedules as an
/// isl_union_map, ownership of which is with the caller. Note that the returned
/// schedules encode both the mapping and the set information.
__isl_give isl_union_map *pluto_schedule(__isl_take isl_union_map *schedules,
                                         __isl_take isl_union_map *reads,
                                         __isl_take isl_union_map *writes,
                                         PlutoContext *context) {
  isl_union_map *dep_raw, *dep_war, *dep_waw, *dep_rar = NULL;

  isl_union_map *empty = isl_union_map_empty(isl_union_map_get_space(reads));

  PlutoOptions *options = context->options;

  compute_deps_isl(reads, writes, schedules, empty, &dep_raw, &dep_war,
                   &dep_waw, &dep_rar, NULL, NULL, options);
  isl_union_map_free(empty);
  isl_union_map_free(dep_rar);

  isl_union_map *dependences = isl_union_map_union(dep_raw, dep_war);
  dependences = isl_union_map_union(dependences, dep_waw);
  isl_union_set *domains = isl_union_map_domain(schedules);

  isl_union_map *pluto_schedules = pluto_transform(
      isl_union_set_copy(domains), dependences, reads, writes, context);
  pluto_schedules = isl_union_map_intersect_domain(pluto_schedules, domains);

  return pluto_schedules;
}

/// Construct a remapping matrix for the transformations in prog's statements
/// and return that.
static Remapping *pluto_get_remapping(PlutoProg *prog) {
  PlutoContext *context = prog->context;
  Remapping *remapping = (Remapping *)malloc(sizeof(Remapping));
  remapping->nstmts = prog->nstmts;
  remapping->stmt_inv_matrices =
      (PlutoMatrix **)malloc(sizeof(PlutoMatrix *) * prog->nstmts);
  remapping->stmt_divs = (int **)malloc(sizeof(int *) * prog->nstmts);

  for (unsigned i = 0; i < prog->nstmts; i++) {
    remapping->stmt_inv_matrices[i] =
        pluto_stmt_get_remapping(prog->stmts[i], &remapping->stmt_divs[i]);
    PLUTO_DEBUG(
        printf("[libpluto] Statement %d Id- %d\n", i, prog->stmts[i]->id));
    PLUTO_DEBUG(pluto_matrix_print(stdout, remapping->stmt_inv_matrices[i]));
  }
  return remapping;
}

static Remapping *
pluto_schedule_and_get_remapping(__isl_take isl_union_set *domains,
                                 __isl_take isl_union_map *dependences,
                                 PlutoContext *context) {
  if (!libpluto_options_validate(context)) {
    isl_union_set_free(domains);
    isl_union_map_free(dependences);
    return NULL;
  }

  PlutoProg *prog = pluto_prog_from_isl_domains_dependences(
      domains, dependences, NULL, NULL, context);

  PLUTO_DEBUG_MORE(printf("Extracted PlutoProg\n"));
  PLUTO_DEBUG(pluto_prog_print(stdout, prog););

  if (pluto_schedule_prog(prog)) {
    /* Failure */
    pluto_prog_free(prog);

    if (!context->options->silent) {
      printf("[libpluto] failure, returning NULL schedules\n");
    }
    return NULL;
  }

  Remapping *remapping = pluto_get_remapping(prog);
  pluto_prog_free(prog);
  return remapping;
}

/// A version of pluto_schedule to get the schedule, parallel loops and
/// remapping all in one shot. Parallel loops are only computed if the
/// 'parallel' option is set. The statements the returned loops point to are
/// freed along with the PlutoProg; only the depths of the loops can be used. On
/// failure, NULL is returned, '*remap' is set to NULL, and there are no
/// parallel loops.
static __isl_give isl_union_map *pluto_parallel_schedule_with_remapping(
    __isl_take isl_union_set *domains, __isl_take isl_union_map *dependences,
    Ploop ***ploops, unsigned *nploops, Remapping **remap,
    PlutoContext *context) {
  if (!libpluto_options_validate(context)) {
    isl_union_set_free(domains);
    isl_union_map_free(dependences);
    return NULL;
  }

  isl_ctx *ctx = isl_union_set_get_ctx(domains);
  isl_space *space = isl_union_set_get_space(domains);

  *ploops = NULL;
  *nploops = 0;
  *remap = NULL;

  PlutoProg *prog = pluto_prog_from_isl_domains_dependences(
      domains, dependences, NULL, NULL, context);

  PLUTO_DEBUG_MORE(printf("Extracted PlutoProg\n"));
  PLUTO_DEBUG(pluto_prog_print(stdout, prog));

  if (pluto_schedule_prog(prog)) {
    /* Failure */
    pluto_prog_free(prog);
    isl_space_free(space);

    if (!context->options->silent) {
      printf("[libpluto] failure, returning NULL schedules\n");
    }
    return NULL;
  }

  *remap = pluto_get_remapping(prog);

  if (context->options->parallel)
    *ploops = pluto_get_dom_parallel_loops(prog, nploops);

  isl_union_map *schedules = pluto_schedules_to_isl(prog, space, ctx);

  pluto_prog_free(prog);

  return schedules;
}

/// A wrapper around pluto_parallel_schedule_with_remapping(). This method
/// accepts the domains, dependences and PlutoOptions as strings and returns a
/// transformed schedule, remapping and parallel loops.
// This function is a HACK. The reason this exists is to allow for easy FFI
// between PolyMage and Pluto. Sending isl objects from PyIsl to libpluto is
// hard (because PyIsl does not seem to have a way to access the underlying C
// object pointer). Hence, the solution is to convert everything to strings,
// and return the generated schedule as a string as well, which is then
// converted back to an ISL object.
void pluto_schedule_str(const char *domains_str, const char *dependences_str,
                        char **schedules_str_buffer_ptr, char **p_loops,
                        Remapping **remapping_ptr, PlutoContext *context) {
  isl_ctx *ctx = isl_ctx_alloc();
  Ploop **ploop;
  unsigned nploop;

  isl_union_set *domains = isl_union_set_read_from_str(ctx, domains_str);
  isl_union_map *dependences =
      isl_union_map_read_from_str(ctx, dependences_str);

  assert(remapping_ptr != NULL);
  isl_union_map *schedule = pluto_parallel_schedule_with_remapping(
      domains, dependences, &ploop, &nploop, remapping_ptr, context);

  if (!schedule) {
    *schedules_str_buffer_ptr = NULL;
    if (context->options->parallel)
      p_loops[0] = NULL;
    isl_ctx_free(ctx);
    return;
  }

  if (context->options->parallel) {
    // The result is a csv list: the number of parallel loops followed by their
    // dimensions. An unsigned int has at most 10 digits; account for a comma
    // (or the null character) after each.
    size_t size = 11 * (nploop + 1);
    p_loops[0] = (char *)malloc(size);
    size_t len = snprintf(p_loops[0], size, "%u", nploop);
    for (unsigned i = 0; i < nploop; i++) {
      len += snprintf(p_loops[0] + len, size - len, ",%u", ploop[i]->depth + 1);
    }
    pluto_loops_free(ploop, nploop);
  }

  isl_printer *printer = isl_printer_to_str(ctx);
  printer = isl_printer_print_union_map(printer, schedule);

  *schedules_str_buffer_ptr = isl_printer_get_str(printer);
  assert(*schedules_str_buffer_ptr != NULL && "isl printer providing empty"
                                              " string");

  isl_printer_free(printer);
  isl_union_map_free(schedule);

  isl_ctx_free(ctx);
}

void pluto_get_remapping_str(const char *domains_str,
                             const char *dependences_str, PlutoContext *context,
                             Remapping *remapping) {
  isl_ctx *ctx = isl_ctx_alloc();
  isl_union_set *domains = isl_union_set_read_from_str(ctx, domains_str);
  isl_union_map *dependences =
      isl_union_map_read_from_str(ctx, dependences_str);

  Remapping *remapping_l =
      pluto_schedule_and_get_remapping(domains, dependences, context);
  if (remapping_l) {
    *remapping = *remapping_l;
    free(remapping_l);
  } else {
    /* Failure: an empty remapping */
    remapping->nstmts = 0;
    remapping->stmt_inv_matrices = NULL;
    remapping->stmt_divs = NULL;
  }
  isl_ctx_free(ctx);
}

void pluto_remapping_free(Remapping remapping) {
  for (unsigned i = 0; i < remapping.nstmts; ++i) {
    pluto_matrix_free(remapping.stmt_inv_matrices[i]);
  }
  free(remapping.stmt_inv_matrices);
  for (unsigned i = 0; i < remapping.nstmts; ++i) {
    free(remapping.stmt_divs[i]);
  }
  free(remapping.stmt_divs);
}

void pluto_schedules_strbuf_free(char *schedules_str_buffer) {
  free(schedules_str_buffer);
}

/// Run Pluto on an OpenSCoP scop. The scop is updated in place with the
/// computed schedules and loop information, and returned. Returns NULL on
/// failure, in which case the scop is left untouched.
osl_scop_p pluto_schedule_osl(osl_scop_p scop, PlutoContext *context) {
  if (scop == NULL || scop->statement == NULL) {
    return NULL;
  }

  if (!libpluto_options_validate(context)) {
    return NULL;
  }

  PlutoProg *prog = osl_scop_to_pluto_prog(scop, context);
  if (prog == NULL) {
    return NULL;
  }

  if (pluto_schedule_prog(prog)) {
    /* Failure */
    pluto_prog_free(prog);

    if (!context->options->silent) {
      printf("[libpluto] failure, returning NULL scop\n");
    }
    return NULL;
  }

  pluto_populate_scop(scop, prog, context);
  pluto_prog_free(prog);

  return scop;
}

bool pluto_options_validate(PlutoOptions *options) {
  /* Make options consistent. */
  if (options->isldep && options->candldep) {
    printf("[pluto] ERROR: only one of isldep and candldep should be "
           "specified)\n");
    return false;
  }

  /* isldep is the default */
  if (!options->isldep && !options->candldep) {
    options->isldep = 1;
  }

  if (options->lastwriter && options->candldep) {
    printf("[pluto] ERROR: --lastwriter is only supported with --isldep\n");
    return false;
  }

  if (options->second_level_tile && options->find_tile_sizes) {
    printf("[pluto] ERROR: Automatic tile size selection is supported only for "
           "one level of tiling\n");
    return false;
  }

  if (options->diamondtile == 1 && options->tile == 0) {
    options->diamondtile = 0;
  }
  if (options->fulldiamondtile == 1 && options->tile == 0) {
    fprintf(stdout,
            "Warning: diamond tiling is enabled but tiling is not enabled\n"
            "Turning off diamond tiling\n");
    options->diamondtile = 0;
    options->fulldiamondtile = 0;
  }

  if (options->multipar == 1 && options->parallel == 0) {
    fprintf(stdout,
            "Warning: multipar needs parallel to be on; turning on parallel\n");
    options->parallel = 1;
  }

  if (options->hybridcut && !(options->fuse == kTypedFuse)) {
    options->fuse = kTypedFuse;
  }

#if defined GLPK || defined GUROBI
  if (options->lp && !(options->glpk || options->gurobi)) {
    if (!options->silent) {
      printf("[pluto] LP option available with a LP solver only. Using GLPK "
             "for lp solving\n");
    }
    options->glpk = 1;
  }

  /* Enable dfp framework with typedfuse or hybridfuse */
  if ((options->fuse == kTypedFuse || options->delayed_cut) && !options->dfp) {
    printf(
        "[pluto] Typed or hybrid fusion is available with DFP framework only. "
        "Using the dfp framework.\n");
    options->dfp = 1;
  }

  if (options->scc_cluster && !options->dfp) {
    printf("[pluto] WARNING: SCC clustering heuristics available wit DFP "
           "framework only.  Using the dfp framework\n");
  }

  /* By default Pluto-dfp uses lp. */
  if (options->dfp && !options->ilp) {
    options->lp = 1;
  }

  if (options->dfp && !(options->glpk || options->gurobi)) {
    if (!options->silent) {
      printf("[pluto] Dfp framework is currently supported with GLPK and "
             "Gurobi solvers.\n");
      printf("[pluto] Using GLPK for constraint solving [default]. Use "
             "--gurobi to use Gurobi instead of GLPK.\n");
    }
    options->glpk = 1;
  }

  if (options->glpk || options->gurobi) {
    /* Turn off islsolve */
    options->islsolve = 0;
    options->pipsolve = 0;
  }
#endif

  // If --pipsolve is provided, disable islsolve.
  if (options->pipsolve) {
    options->islsolve = 0;
  }

  if (options->dfp && !(options->glpk || options->gurobi)) {
    printf("[pluto] ERROR: DFP framework is currently supported with GLPK or "
           "GUROBI solvers only. Run ./configure --help to for more "
           "information on using different solvers with Pluto.\n");
    return false;
  }

  if (options->fuse == kTypedFuse && !options->dfp) {
    printf("[pluto] ERROR: Typed or hybrid fusion is available with dfp "
           "framework only which requires an LP solver. Configure pluto with "
           "--enable-glpk or --enable-gurobi\n");
    return false;
  }
  if (options->delayed_cut && !options->dfp) {
    printf("[pluto] ERROR: Delayedcut is available with dfp "
           "framework only which requires an LP solver. Configure pluto with "
           "--enable-glpk or --enable-gurobi\n");
    return false;
  }

  /* Make lastwriter default with dfp. This removes transitive dependences and
   * hence reduces FCG construction time. */
  if (options->dfp && !options->lastwriter) {
    if (!options->silent) {
      printf("[pluto] Enabling lastwriter dependence analysis with DFP\n");
    }
    options->lastwriter = 1;
  }

  /* Typed fuse is available with clustered FCG approach only */
  if (options->fuse == kTypedFuse && options->dfp && !options->scc_cluster) {
    if (!options->silent) {
      printf("[pluto] Typed fuse supported only with clustered FCG approach. "
             "Turning on SCC clustering\n");
    }
    options->scc_cluster = 1;
  }

  if (options->dfp && options->per_cc_obj) {
    printf("[pluto] ERROR: Per CC connected component objective is not "
           "supported with DFP framework.\n");
    return false;
  }

  return true;
}
