/*
 * Pluto: An automatic parallelizer and locality optimizer
 *
 * Copyright (C) 2007 Uday Bondhugula
 *
 * This software is available under the MIT license. Please see LICENSE
 * in the top-level directory for details.
 *
 * This file is part of libpluto.
 *
 */
#ifndef _TRANSFORMS_H_
#define _TRANSFORMS_H_

#include <stdbool.h>

typedef struct band Band;
typedef struct plutoProg PlutoProg;
typedef struct statement Stmt;
typedef struct pLoop Ploop;

void pluto_sink_statement(Stmt *stmt, unsigned depth, int val, PlutoProg *prog);
void pluto_tile_scattering_dims(PlutoProg *prog, Band **bands, unsigned nbands,
                                bool tile_second_level);
void pluto_sink_transformation(Stmt *stmt, unsigned pos);
void pluto_make_innermost_loop(Ploop *loop, unsigned last_level,
                               bool move_across_scalar_hyperplanes,
                               PlutoProg *prog);
void pluto_stmt_loop_interchange(Stmt *stmt, unsigned level1, unsigned level2);

#endif
