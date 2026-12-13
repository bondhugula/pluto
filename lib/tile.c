/*
 * Pluto: An automatic parallelizer and locality optimizer
 *
 * Copyright (C) 2007-2012 Uday Bondhugula
 *
 * This software is available under the MIT license. Please see LICENSE in the
 * top-level directory for details.
 *
 * This file is part of libpluto.
 *
 */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include "constraints.h"
#include "math_support.h"
#include "pluto/matrix.h"
#include "pluto/pluto.h"
#include "post_transform.h"
#include "program.h"
#include "tile_size_selection_model.h"
#include "transforms.h"

/* Reads the integers at the start of the file at `path`, up to the first
 * one that cannot be read, into a newly allocated `*vals` of `*nvals`
 * elements. Returns false, and allocates nothing, if the file cannot be
 * opened. */
static bool read_ints_from_file(const char *path, int **vals, unsigned *nvals) {
  FILE *file = fopen(path, "r");
  if (!file)
    return false;

  unsigned capacity = 16;
  *vals = (int *)malloc(capacity * sizeof(int));
  *nvals = 0;
  int val;
  while (fscanf(file, "%d", &val) == 1) {
    if (*nvals == capacity) {
      capacity *= 2;
      *vals = (int *)realloc(*vals, capacity * sizeof(int));
    }
    (*vals)[(*nvals)++] = val;
  }

  fclose(file);
  return true;
}

/* Sets the first-level tile sizes of the `num_tile_dims` dimensions of a band
 * starting at depth `first_loop` from `sizes[0..nsizes)`, one value per loop
 * dimension; scalar dimensions consume no value. `tile_sizes` must hold the
 * default sizes on entry. When values run out, the remaining loop dimensions
 * keep the default size, or repeat the last value with
 * options->tile_sizes_repeat_last. Sets `*nconsumed` to the number of values
 * used, and returns false if there were not enough of them (with no repeat)
 * or one of them was invalid, in which case the second-level ratios should
 * not be read from what follows the sizes. */
static bool assign_band_tile_sizes(const int *sizes, unsigned nsizes,
                                   int *tile_sizes, unsigned num_tile_dims,
                                   Stmt **stmts, unsigned nstmts,
                                   unsigned first_loop, PlutoOptions *options,
                                   unsigned *nconsumed) {
  bool enough = true;
  unsigned consumed = 0;

  for (unsigned i = 0; i < num_tile_dims; i++) {
    unsigned j;
    for (j = 0; j < nstmts; j++) {
      if (pluto_is_hyperplane_loop(stmts[j], first_loop + i))
        break;
    }
    if (j == nstmts) {
      /* Size set for scalar dimension doesn't matter */
      tile_sizes[i] = 42;
      continue;
    }
    if (consumed < nsizes) {
      tile_sizes[i] = sizes[consumed++];
      if (tile_sizes[i] < 1) {
        printf("ERROR: invalid tile size %d; using default tile sizes\n",
               tile_sizes[i]);
        for (unsigned k = 0; k < num_tile_dims; k++)
          tile_sizes[k] = DEFAULT_FIRST_LEVEL_TILE_SIZE;
        *nconsumed = consumed;
        return false;
      }
    } else if (options->tile_sizes_repeat_last && consumed > 0) {
      tile_sizes[i] = sizes[consumed - 1];
    } else {
      /* Keep the default size. */
      enough = false;
    }
  }

  if (!enough)
    printf("WARNING: not enough tile sizes provided; using default (%d) for "
           "the remaining dimensions\n",
           DEFAULT_FIRST_LEVEL_TILE_SIZE);

  *nconsumed = consumed;
  return enough;
}

/* Sets the second-level/first-level tile size ratios of the `num_tile_dims`
 * dimensions of a band from `ratios[0..nratios)`. When values run out, the
 * remaining dimensions repeat the last value with
 * options->tile_sizes_repeat_last; otherwise, all ratios are set to the
 * default. */
static void assign_band_l2_tile_size_ratios(const int *ratios, unsigned nratios,
                                            int *second_level_tile_size_ratios,
                                            unsigned num_tile_dims,
                                            PlutoOptions *options) {
  unsigned i;
  for (i = 0; i < num_tile_dims; i++) {
    int ratio;
    if (i < nratios)
      ratio = ratios[i];
    else if (options->tile_sizes_repeat_last && nratios > 0)
      ratio = ratios[nratios - 1];
    else
      break;
    if (ratio < 1) {
      printf("ERROR: invalid second level tile size ratio %d; using "
             "default\n",
             ratio);
      break;
    }
    second_level_tile_size_ratios[i] = ratio;
  }

  if (i < num_tile_dims) {
    if (i == nratios && options->second_level_tile)
      printf("WARNING: not enough second level tile sizes provided; using "
             "default\n");
    for (i = 0; i < num_tile_dims; i++) {
      second_level_tile_size_ratios[i] = DEFAULT_SECOND_LEVEL_TILE_SIZE_RATIO;
    }
  }
}

/* Sets the tile sizes and second-level ratios of `band` from the options or,
 * failing that, from the values `file_vals[0..nfile_vals)` of the tile sizes
 * file (NULL when there is none). Both arrays must hold the defaults on
 * entry; they are left as they are when no sizes are provided. */
static void set_band_tile_sizes(Band *band, const int *file_vals,
                                unsigned nfile_vals, int *tile_sizes,
                                int *second_level_tile_size_ratios,
                                PlutoOptions *options) {
  unsigned num_tile_dims = band->width;
  if (options->ft >= 0 && options->lt >= 0) {
    num_tile_dims = options->lt - options->ft + 1;
  }

  const int *sizes = NULL;
  unsigned nsizes = 0;
  if (options->tile_sizes != NULL) {
    sizes = options->tile_sizes;
    nsizes = options->tile_sizes_len;
  } else if (file_vals != NULL) {
    sizes = file_vals;
    nsizes = nfile_vals;
  }

  bool sizes_ok = false;
  unsigned nconsumed = 0;
  if (sizes != NULL) {
    sizes_ok = assign_band_tile_sizes(sizes, nsizes, tile_sizes, num_tile_dims,
                                      band->loop->stmts, band->loop->nstmts,
                                      band->loop->depth, options, &nconsumed);
  }

  if (options->l2_tile_size_ratios != NULL) {
    assign_band_l2_tile_size_ratios(
        options->l2_tile_size_ratios, options->l2_tile_size_ratios_len,
        second_level_tile_size_ratios, num_tile_dims, options);
  } else if (sizes == file_vals && file_vals != NULL && sizes_ok) {
    /* In the file, the ratios follow the first-level sizes. */
    assign_band_l2_tile_size_ratios(
        file_vals + nconsumed, nfile_vals - nconsumed,
        second_level_tile_size_ratios, num_tile_dims, options);
  }
}

/*
 * Reschedule a diamond tile
 */
static int pluto_diamond_tile_reschedule(PlutoProg *prog) {
  int retval = 0;

  for (unsigned i = 0; i < prog->nstmts; i++) {
    if (prog->stmts[i]->evicted_hyp) {
      int evicted_hyp_pos = prog->stmts[i]->evicted_hyp_pos;
      unsigned fl = prog->stmts[i]->dim - prog->stmts[i]->dim_orig;
      PlutoMatrix *evicted_hyp = prog->stmts[i]->evicted_hyp;
      assert(fl + evicted_hyp->ncols == prog->stmts[i]->trans->ncols);
      for (unsigned j = 0; j < evicted_hyp->ncols; j++) {
        int64_t tmp = evicted_hyp->val[0][j];
        evicted_hyp->val[0][j] =
            prog->stmts[i]->trans->val[fl + evicted_hyp_pos][fl + j];
        prog->stmts[i]->trans->val[fl + evicted_hyp_pos][fl + j] = tmp;
      }
      retval = 1;
    }
  }

  return retval;
}

/* Manipulates statement domain and transformation to tile scattering
 * dimensions from firstD to lastD */
void pluto_tile_band(PlutoProg *prog, Band *band, int *tile_sizes) {
  unsigned npar = prog->npar;

  unsigned firstD = band->loop->depth;
  unsigned lastD = band->loop->depth + band->width - 1;

  unsigned num_domain_supernodes[band->loop->nstmts];

  for (unsigned s = 0; s < band->loop->nstmts; s++) {
    num_domain_supernodes[s] = 0;
  }

  for (unsigned depth = firstD; depth <= lastD; depth++) {
    for (unsigned s = 0; s < band->loop->nstmts; s++) {
      Stmt *stmt = band->loop->stmts[s];
      /* 1. Specify tiles in the original domain.
       * NOTE: tile shape info comes in here */

      /* 1.1 Add additional dimensions */
      char iter[13];
      snprintf(iter, sizeof(iter), "zT%u", stmt->dim);

      PlutoHypType hyp_type =
          (stmt->hyp_types[depth + depth - firstD] == H_SCALAR)
              ? H_SCALAR
              : H_TILE_SPACE_LOOP;

      /* 1.2 Specify tile shapes in the original domain */
      if (hyp_type != H_SCALAR) {
        assert(tile_sizes[depth - firstD] >= 1);
        /* Domain supernodes aren't added for scalar dimensions */
        pluto_stmt_add_dim(stmt, num_domain_supernodes[s], depth, iter,
                           hyp_type, prog);
        /* Add relation b/w tile space variable and intra-tile variables like
         * 32*xt <= 2t+i <= 32xt + 31 */
        /* Lower bound */
        pluto_constraints_add_inequality(stmt->domain);

        for (unsigned j = num_domain_supernodes[s] + 1; j < stmt->dim + npar;
             j++) {
          stmt->domain->val[stmt->domain->nrows - 1][j] =
              stmt->trans
                  ->val[firstD + (depth - firstD) + 1 + (depth - firstD)][j];
        }

        stmt->domain->val[stmt->domain->nrows - 1][num_domain_supernodes[s]] =
            -tile_sizes[depth - firstD];

        stmt->domain->val[stmt->domain->nrows - 1][stmt->domain->ncols - 1] =
            stmt->trans
                ->val[(depth - firstD) + 1 + depth][stmt->dim + prog->npar];

        PlutoConstraints *lb =
            pluto_constraints_select_row(stmt->domain, stmt->domain->nrows - 1);
        pluto_update_deps(stmt, lb, prog);
        pluto_constraints_free(lb);

        /* Upper bound */
        pluto_constraints_add_inequality(stmt->domain);
        for (unsigned j = num_domain_supernodes[s] + 1; j < stmt->dim + npar;
             j++) {
          stmt->domain->val[stmt->domain->nrows - 1][j] =
              -stmt->trans
                   ->val[firstD + (depth - firstD) + 1 + (depth - firstD)][j];
        }

        stmt->domain->val[stmt->domain->nrows - 1][num_domain_supernodes[s]] =
            tile_sizes[depth - firstD];

        stmt->domain->val[stmt->domain->nrows - 1][stmt->domain->ncols - 1] =
            -stmt->trans
                 ->val[(depth - firstD) + 1 + depth][stmt->dim + prog->npar] +
            tile_sizes[depth - firstD] - 1;

        PlutoConstraints *ub =
            pluto_constraints_select_row(stmt->domain, stmt->domain->nrows - 1);
        pluto_update_deps(stmt, ub, prog);
        pluto_constraints_free(ub);

        num_domain_supernodes[s]++;

      } else {
        /* The scattering function for the tile space iterator is set to be
         * the same as that of its associated domain iterator.
         * Dimension is not a loop; tile it trivially.
         */
        pluto_stmt_add_hyperplane(stmt, H_SCALAR, depth);
        for (unsigned j = 0; j < stmt->dim + npar + 1; j++) {
          stmt->trans->val[depth][j] =
              stmt->trans
                  ->val[firstD + (depth - firstD) + 1 + (depth - firstD)][j];
        }
      }
      stmt->num_tiled_loops++;
      stmt->first_tile_dim = firstD;
      stmt->last_tile_dim = lastD;
    } /* all statements */
  }   /* all scats to be tiled */
}

/*
 * Updates statement domains and transformations to represent the new
 * tiled code. A schedule of tiles is created for parallel execution if
 * --parallel is on. Intra-tile optimization is done as part of this as well.
 */
void pluto_tile(PlutoProg *prog) {
  unsigned nbands, i, j, n_ibands, num_tiled_levels, nloops;
  Band **bands, **ibands;
  bands = pluto_get_outermost_permutable_bands(prog, &nbands);
  /* Tiling has not been done yet. Hence num_tiled_levels argument to
   * pluto_get_innermost_permutable_bands is 0. */
  ibands = pluto_get_innermost_permutable_bands(prog, 0, &n_ibands);
  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  PLUTO_DEBUG(printf("[pluto_tile] Outermost tilable bands\n"););
  PLUTO_DEBUG(pluto_bands_print(bands, nbands););
  PLUTO_DEBUG(printf("[pluto_tile] Innermost tilable bands\n"););
  PLUTO_DEBUG(pluto_bands_print(ibands, n_ibands););

  num_tiled_levels = 0;

  /*
   * Create bands for innermost parallel loops to be 1-d tiled
   * if they are not dominated by any band
   */
  Ploop **loops = pluto_get_parallel_loops(prog, &nloops);
  for (i = 0; i < nloops; i++) {
    if (pluto_loop_is_innermost(loops[i], prog)) {
      for (j = 0; j < nbands; j++) {
        if (is_loop_dominated(loops[i], bands[j]->loop, prog))
          break;
      }
      if (j == nbands) {
        bands = (Band **)realloc(bands, (nbands + 1) * sizeof(Band *));
        bands[nbands++] = pluto_band_alloc(loops[i], 1);
      }
    }
  }
  pluto_loops_free(loops, nloops);

  /* Now, we are ready to tile */
  if (options->lt >= 0 && options->ft >= 0) {
    /* User option specified tiling */
    assert(options->ft < prog->num_hyperplanes);
    assert(options->lt < prog->num_hyperplanes);
    assert(options->ft <= options->lt);
  }

  // Tiling for the first level.
  pluto_tile_scattering_dims(prog, bands, nbands, false);
  num_tiled_levels++;
  if (options->second_level_tile) {
    // Tile for another level.
    pluto_tile_scattering_dims(prog, bands, nbands, true);
    num_tiled_levels++;
  }

  /* Detect properties after tiling */
  pluto_compute_dep_directions(prog);
  pluto_compute_dep_satisfaction(prog);

  if (!options->silent) {
    fprintf(stdout, "[Pluto] After tiling:\n");
    pluto_transformations_pretty_print(prog);
  }

  if (options->diamondtile) {
    int retval;
    retval = pluto_diamond_tile_reschedule(prog);

    if (retval) {
      pluto_compute_dep_directions(prog);
      pluto_compute_dep_satisfaction(prog);
      if (!options->silent) {
        printf("[Pluto] After diamond tile reschedule\n");
        pluto_transformations_pretty_print(prog);
      }
    }
  }

  if (options->intratileopt) {
    bool retval = false;
    for (i = 0; i < nbands; i++) {
      retval |=
          pluto_intra_tile_optimize_band(bands[i], num_tiled_levels, prog);
    }
    if (retval) {
      pluto_compute_dep_directions(prog);
      pluto_compute_dep_satisfaction(prog);
      if (!options->silent) {
        printf("[Pluto] After intra-tile optimize\n");
        pluto_transformations_pretty_print(prog);
      }
    }
  }

  if (options->parallel) {
    int retval = pluto_create_tile_schedule(prog, bands, nbands);
    if (retval && !options->silent) {
      printf("[Pluto] After tile scheduling:\n");
      pluto_transformations_pretty_print(prog);
    }
  }
  pluto_bands_free(bands, nbands);
  pluto_bands_free(ibands, n_ibands);
}

/// Tiles scattering functions for all bands; if tile_second_level is true,
/// perform another level of tiling.
void pluto_tile_scattering_dims(PlutoProg *prog, Band **bands, unsigned nbands,
                                bool tile_second_level) {
  int tile_sizes[prog->num_hyperplanes];
  int second_level_tile_size_ratios[prog->num_hyperplanes];

  Stmt **stmts = prog->stmts;

  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  /* Sizes given in the options take precedence over the tile sizes file. */
  int *file_vals = NULL;
  unsigned nfile_vals = 0;
  if (!options->find_tile_sizes && options->tile_sizes == NULL &&
      options->tile_sizes_file != NULL) {
    read_ints_from_file(options->tile_sizes_file, &file_vals, &nfile_vals);
  }

  for (unsigned b = 0; b < nbands; b++) {
    /* Start every band from the defaults, so that sizes set for one band do
     * not leak into the next. */
    for (unsigned j = 0; j < prog->num_hyperplanes; j++) {
      tile_sizes[j] = DEFAULT_FIRST_LEVEL_TILE_SIZE;
      second_level_tile_size_ratios[j] = DEFAULT_SECOND_LEVEL_TILE_SIZE_RATIO;
    }

    if (options->find_tile_sizes)
      find_tile_sizes(bands[b], prog, tile_sizes);
    else
      set_band_tile_sizes(bands[b], file_vals, nfile_vals, tile_sizes,
                          second_level_tile_size_ratios, options);

    if (tile_second_level) {
      pluto_tile_band(prog, bands[b], second_level_tile_size_ratios);
    } else {
      pluto_tile_band(prog, bands[b], tile_sizes);
    }
  } /* all bands */
  free(file_vals);

  /* Sink everything to the same depth */
  unsigned max = 0, curr;
  for (unsigned i = 0; i < prog->nstmts; i++) {
    max = PLMAX(stmts[i]->trans->nrows, max);
  }
  for (unsigned i = 0; i < prog->nstmts; i++) {
    curr = stmts[i]->trans->nrows;
    for (unsigned j = curr; j < max; j++) {
      pluto_sink_transformation(stmts[i], stmts[i]->trans->nrows);
    }
  }

  curr = prog->num_hyperplanes;
  for (unsigned depth = curr; depth < max; depth++) {
    pluto_prog_add_hyperplane(prog, depth, H_UNKNOWN);
  }
  /* Re-detect hyperplane types (H_SCALAR, H_LOOP) */
  pluto_detect_hyperplane_types(prog);
  pluto_detect_hyperplane_types_stmtwise(prog);
}

/// Transform a band of dimensions to get a wavefront (a wavefront of tiles
/// typically). Returns true if something was done, false otherwise.
static bool pluto_create_tile_schedule_band(PlutoProg *prog, Band *band) {
  /* No need to create tile schedule */
  if (pluto_loop_is_parallel(prog, band->loop))
    return false;

  PlutoContext *context = prog->context;
  PlutoOptions *options = context->options;

  /* A band can have scalar dimensions; it starts from a loop */
  int loop_depths[band->width];
  loop_depths[0] = band->loop->depth;
  /* Number of dimensions which are loops for all statements in this band. */
  unsigned nloops = 1;
  for (unsigned depth = band->loop->depth + 1;
       depth < band->loop->depth + band->width; depth++) {
    unsigned j;
    for (j = 0; j < band->loop->nstmts; j++) {
      if (pluto_is_hyperplane_scalar(band->loop->stmts[j], depth))
        break;
    }
    if (j == band->loop->nstmts) {
      /* All of them are loops */
      loop_depths[nloops++] = depth;
    }
  }

  if (nloops <= 1) {
    /* Band doesn't have at least two dimensions for which all
     * statements have loops at those dimensions */
    return false;
  }

  /* Number of inner parallel dims the wavefront will yield */
  unsigned nip_dims;

  /* loop_depths[0...nloops-1] are the depths for which a tile schedule
   * can be created */
  if (options->multipar) {
    /* Full multi-dimensional wavefront */
    nip_dims = nloops - 1;
  } else {
    /* just use the first two to create a tile schedule */
    nip_dims = 1;
  }

  /* Wavefront satisfies all deps, all inner loops in the band will
   * become parallel */
  unsigned first = band->loop->depth;

  if (!options->innerpar) {
    /* Create the wavefront */
    for (unsigned i = 0; i < band->loop->nstmts; i++) {
      Stmt *stmt = band->loop->stmts[i];
      for (unsigned k = 1; k <= nip_dims; k++) {
        for (unsigned j = 0; j < stmt->trans->ncols; j++) {
          stmt->trans->val[first][j] += stmt->trans->val[loop_depths[k]][j];
        }
      }
    }
  }

  PLUTO_DEBUG(
      printf("[pluto_create_tile_schedule] Created tile schedule for "););
  PLUTO_DEBUG(printf("t%d to t%d\n", first + 1, loop_depths[nip_dims] + 1));

  /* Update dependence satisfaction levels (better to do this instead of
   * a complete complex dep satisfaction check since we know that the tile
   * schedule will satisfy the dependences satisfied by all the dimensions
   * that it is a sum of) */
  for (unsigned i = 0; i < prog->ndeps; i++) {
    Dep *dep = prog->deps[i];
    /* satvecs should have been computed */
    if (IS_RAR(dep->type))
      continue;
    if (pluto_stmt_is_member_of(prog->stmts[dep->src]->id, band->loop->stmts,
                                band->loop->nstmts) &&
        pluto_stmt_is_member_of(prog->stmts[dep->dest]->id, band->loop->stmts,
                                band->loop->nstmts)) {
      for (unsigned k = 1; k <= nip_dims; k++) {
        dep->satvec[first] |= dep->satvec[loop_depths[k]];
        dep->satvec[loop_depths[k]] = 0;
      }
    }
  }
  /* Recompute dep directions? Not needed. */

  return true;
}

/// Returns true if something was done.
bool pluto_create_tile_schedule(PlutoProg *prog, Band **bands,
                                unsigned nbands) {
  PlutoContext *context = prog->context;
  PLUTO_DEBUG(printf("creating tile schedule for bands: \n"););
  PLUTO_DEBUG(pluto_bands_print(bands, nbands););

  bool retval = false;
  for (unsigned i = 0; i < nbands; i++) {
    retval |= pluto_create_tile_schedule_band(prog, bands[i]);
  }
  return retval;
}
