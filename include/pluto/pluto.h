/******************************************************************************
 *               libpluto -  A library version of Pluto
 ******************************************************************************
 *
 * Copyright (C) 2012 Uday Bondhugula
 *
 * This software is available under the MIT license. Please see LICENSE in the
 * top-level directory for details.
 *
 * This file is part of libpluto.
 *
 */
#ifndef PLUTO_PLUTO_H
#define PLUTO_PLUTO_H

#include "isl/ctx.h"
#include "isl/union_map_type.h"

#include <stdint.h>

typedef struct pluto_matrix PlutoMatrix;

#if defined(__cplusplus)
extern "C" {
#endif

/* Fusion options for options->fuse */
enum fusionType {
  /* Do not fuse across SCCs */
  kNoFuse,

  /* Geared towards maximal fusion, but not really maximal fusion. */
  kMaximalFuse,

  /* Does not fuse nests with different dimensionality. */
  kSmartFuse,

  /* Fuses SCCs only if fusion does not result in loss of parallelism. */
  kTypedFuse
};
typedef enum fusionType FusionType;

struct plutoOptions {

  /* To tile or not? */
  int tile;

  /* Intra-tile optimization */
  int intratileopt;

  /* Diamond tiling for concurrent startup; enables concurrent startup along
   * one dimension. */
  int diamondtile;

  /* Use per connected component u and w instead of single u and w for the whole
   * program. */
  int per_cc_obj;

  /* Extract scop information from libpet */
  int pet;

  /* Enables concurrent startup along all dimensions of a band rather than
   * just one; used with diamond tiling. */
  int fulldiamondtile;

  /* Parallelization */
  int parallel;

  /* prefer pure inner parallelism to pipelined parallelism */
  int innerpar;

  /* Automatic unroll-jamming of loops */
  int unrolljam;

  /* unroll/jam factor */
  int ufactor;

  /* Enable or disable post-transformations to make code amenable to
   * vectorization (default - enabled) */
  int prevector;

  /* consider RAR dependences */
  int rar;

  /* Decides the fusion algorithm */
  FusionType fuse;

  /* With DFP, delay the cut between SCCs of different dimensionalities until
   * no hyperplane can be found. Experimental. */
  int delayed_cut;

  /* Typed fuse at outer levels, max fuse at inner levels */
  int hybridcut;

  /* parameters will be assumed to be at least this much */
  /* This is appended to the context passed to cloog */
  int codegen_context;

  /* Loop depth (1-indexed) to force as parallel */
  int forceparallel;

  /* multiple (currently two) degrees of pipelined parallelism */
  int multipar;

  /// Tile a second time for the next level of the memory hierarchy. By
  /// default tiling is done only for one level. A second level of tiling may
  /// in several cases reduce the number of tiles available for parallel
  /// execution.
  int second_level_tile;

  /// Automatically find tile sizes for each permutable band using a tile size
  /// selection model.
  int find_tile_sizes;

  /// Cache size in bytes.
  uint64_t cache_size;

  /// Size in bytes of each data element.
  unsigned data_element_size;

  /* NOTE: --ft and --lt are to manually force tiling depths */
  /* First depth to tile (starting from 0) */
  int ft;
  /* Last depth to tile (indexed from 0)  */
  int lt;

  /* Output for debugging */
  int debug;

  /* More debugging output */
  int moredebug;

  /* Identity transformation */
  int identity;

  /* Generate scheduling pragmas for Bee+Cl@k */
  int bee;

  /* Force this for cloog's -f */
  int cloogf;

  /* Force this for cloog's -l */
  int cloogl;

  /* Enable cloog's -sh (simple convex hull) */
  int cloogsh;

  /* Enable cloog's -backtrack */
  int cloogbacktrack;

  /* Use isl to compute dependences (default) */
  int isldep;

  /* Use candl to compute dependences */
  int candldep;

  /* Access-wise dependences with ISL */
  int isldepaccesswise;

  /* Coalesce ISL deps */
  int isldepcoalesce;

  /* Compute lastwriter for dependences */
  int lastwriter;

  /* DEV: Don't use cost function */
  int nodepbound;

  /* hard upper bound for transformation coefficients */
  int coeff_bound;

  /* Ask candl to privatize */
  int scalpriv;

  /* No output from Pluto if everything goes right */
  int silent;

  /* Read input from a .scop file */
  int readscop;

  /* Use PIP as the ILP solver. */
  int pipsolve;

  /* Use isl as the ILP solver. */
  int islsolve;

  /* Use glpk as the ILP solver. */
  int glpk;

  /* Use gurobi as the ILP solver. */
  int gurobi;

  /* Use lp instead of ILP. */
  int lp;

  /* Use pluto-(i)lp-dfp framework instead of pluto-ilp */
  int dfp;

  /* Use ILP with pluto-dfp instead of LP. */
  int ilp;

  /* Use LP solutions to colour SCCs */
  int lpcolour;

  /* Cluster the statements of the SCC. Currently supported only with the
   * DFP-based approach. */
  int scc_cluster;

  /* Index set splitting */
  int iss;

  /* Output file name supplied from -o */
  char *out_file;

  /* Polyhedral compile time stats */
  int time;

  /* fast linear independence check */
  int flic;
};
typedef struct plutoOptions PlutoOptions;

PlutoOptions *pluto_options_alloc(void);
void pluto_options_free(PlutoOptions *options);

typedef struct plutoContext {
  PlutoOptions *options;
} PlutoContext;

PlutoContext *pluto_context_alloc(void);
void pluto_context_free(PlutoContext *context);

/// Run the Pluto transformation algorithm on the provided domains and
/// dependences. Read and write accesses can be optionally provided (NULL
/// otherwise); if they are provided, they are exploited for certain late
/// transformations (for intra-tile optimization in particular). Returns the
/// schedules as an isl_union_map, ownership of which is with the caller, or
/// NULL on failure.
__isl_give isl_union_map *pluto_transform(__isl_take isl_union_set *domains,
                                          __isl_take isl_union_map *dependences,
                                          __isl_take isl_union_map *reads,
                                          __isl_take isl_union_map *writes,
                                          PlutoContext *context);

/// Use the Pluto transformation algorithm on the domains cum schedules provided
/// in `schedules' and with the read and write access relations provided in
/// `reads' and `writes' respectively. Returns the schedules as an
/// isl_union_map, ownership of which is with the caller, or NULL on failure.
/// Note that the returned schedules encode both the mapping and the set
/// information.
__isl_give isl_union_map *pluto_schedule(__isl_take isl_union_map *schedules,
                                         __isl_take isl_union_map *reads,
                                         __isl_take isl_union_map *writes,
                                         PlutoContext *context);

/*
 * Structure to hold iterator remapping information ---
 * consists of the number of statements, the remapping matrices, and the divs.
 */
struct remapping {
  unsigned nstmts;
  PlutoMatrix **stmt_inv_matrices;
  int **stmt_divs;
};
typedef struct remapping Remapping;

/// Run the Pluto transformation algorithm on the domains and dependences
/// provided as strings, and return the schedules as a string in
/// `*schedules_str_buffer_ptr' (free it with pluto_schedules_strbuf_free()) and
/// the remapping in `*remapping_ptr'. If the `parallel' option is set,
/// `p_loops[0]' is set to a malloc'ed comma-separated list of the number of
/// parallel loops followed by their depths (1-indexed). On failure,
/// `*schedules_str_buffer_ptr', `*remapping_ptr' and, if the `parallel' option
/// is set, `p_loops[0]' are set to NULL.
// This function is a HACK. The reason this exists is to allow for easy FFI
// between PolyMage and Pluto. Sending isl objects from PyIsl to libpluto is
// hard (because PyIsl does not seem to have a way to access the underlying C
// object pointer). Hence, the solution is to convert everything to strings,
// and return the generated schedule as a string as well, which is then
// converted back to an ISL object.
void pluto_schedule_str(const char *domains_str, const char *dependences_str,
                        char **schedules_str_buffer_ptr, char **p_loops,
                        Remapping **remapping_ptr, PlutoContext *context);

/// Run the Pluto transformation algorithm on the domains and dependences
/// provided as strings, and store only the remapping in `*remapping'. On
/// failure, the remapping is empty.
void pluto_get_remapping_str(const char *domains_str,
                             const char *dependences_str, PlutoContext *context,
                             Remapping *remapping);

/// Free the matrices and divs of `remapping'; not the structure itself.
void pluto_remapping_free(Remapping remapping);

/// Free the schedules string returned by pluto_schedule_str().
void pluto_schedules_strbuf_free(char *schedules_str_buffer);

#if defined(__cplusplus)
}
#endif

#endif // PLUTO_PLUTO_H
