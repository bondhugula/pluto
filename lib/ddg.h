/*
 * Pluto: An automatic parallelizer and locality optimizer
 *
 * Copyright (C) 2007-2012 Uday Bondhugula
 *
 * This software is available under the MIT license. Please see LICENSE
 * in the top-level directory for details.
 *
 * This file is part of libpluto.
 *
 */
#ifndef _DDG_H_
#define _DDG_H_

#include <stdbool.h>

typedef struct pluto_matrix PlutoMatrix;
typedef struct plutoContext PlutoContext;

/* Vertex of a graph */
struct vertex {
  /* In PLUTO code, the id here is the same as the Stmt ID */
  unsigned id;
  int vn;
  int fn;

  /* This gives the offset of the Statement in the FCG. In the
   * FCG this field will give the id of the statement */
  unsigned fcg_stmt_offset;
  /* Id of the SCC this vertex belongs to */
  int scc_id;
  /* Id of the Connected Component this vertex belongs to */
  int cc_id;
};
typedef struct vertex Vertex;

struct scc {
  /* Number of vertices in it */
  unsigned size;

  /* Maximum dimensionality of the statements in this SCC */
  unsigned max_dim;

  /* Id of this SCC */
  unsigned id;

  /* Stmt IDs of the vertices in the SCC */
  int *vertices;

  /* Set to 1 if the scc is parallel. */
  int is_parallel;

  /* Rational hyperplane that weakly satisfies all the dependences in the SCC.
   * This can be scaled to an integral hyperplane */
  double *sol;

  /* Points to the first vertex in the FCG corresponding to this scc,
   * when used with the SCC-based clustering heuristic */
  unsigned fcg_scc_offset;

  /* True if the SCC is coloured with the current colour, else false. */
  bool is_scc_coloured;

  /* True if a parallel hyperplane has already been found for
   * this SCC, false otherwise. */
  bool has_parallel_hyperplane;

  /* True if the SCC has a stencil dependence pattern, false otherwise. */
  bool is_scc_stencil;
};
typedef struct scc Scc;

struct graph {
  /* List of vertices. For Pluto, this list of vertices directly corresponds to
   * the list of statements in the order they appear in Stmt *stmts with the ID
   * of a vertex being the same as the statement ID. */
  Vertex *vertices;
  unsigned nVertices;

  /* Number of vertices that have already been coloured */
  unsigned num_coloured_vertices;

  /* Adjacency matrix */
  PlutoMatrix *adj;

  Scc *sccs;
  int num_sccs;

  int num_ccs;

  /* Indicates whether the graph has to be rebuilt. Used by pluto-dfp in order
   * to rebuild only when necessary */
  bool to_be_rebuilt;

  PlutoContext *context;
};
typedef struct graph Graph;

#if defined(__cplusplus)
extern "C" {
#endif

Graph *graph_alloc(unsigned nVertices, PlutoContext *context);
void graph_free(Graph *g);
void graph_print_sccs(Graph *g);
void dfs_for_scc(Graph *g);
Graph *get_undirected_graph(const Graph *g);
Graph *graph_transpose(Graph *g);
void dfs(Graph *g);
void dfs_vertex(Graph *g, Vertex *v, int *time);
void compute_transitive_closure(Graph *g);

bool is_adjacent(Graph *, unsigned, unsigned);
void compute_scc_vertices(Graph *ddg);
void print_scc_vertices(int scc_id, Graph *g);
void free_scc_vertices(Graph *ddg);

#if defined(__cplusplus)
}
#endif

#endif
