/*
 * Pluto: An automatic parallelizer and locality optimizer
 *
 * Copyright (C) 2007-2008 Uday Bondhugula
 *
 * This software is available under the MIT license. Please see LICENSE
 * in the top-level directory for details.
 *
 * This file is part of libpluto.
 *
 */
#ifndef _MATH_SUPPORT_H
#define _MATH_SUPPORT_H

#include <gmp.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

typedef struct plutoContext PlutoContext;
typedef struct pluto_matrix PlutoMatrix;

#define PLMAX(a, b) (((a) >= (b)) ? (a) : (b))
#define PLMIN(a, b) (((a) <= (b)) ? (a) : (b))
#define PLABS(a) (((a) >= 0) ? (a) : -(a))

#if defined(__cplusplus)
extern "C" {
#endif

void pluto_matrix_print(FILE *, const PlutoMatrix *);
PlutoMatrix *pluto_matrix_alloc(int nrows, int ncols, PlutoContext *context);
void pluto_matrix_free(PlutoMatrix *mat);
PlutoMatrix *pluto_matrix_dup(const PlutoMatrix *src);
void pluto_matrix_set(PlutoMatrix *mat, int val);
PlutoMatrix *pluto_matrix_input(FILE *fp, PlutoContext *context);

PlutoMatrix *pluto_matrix_inverse(PlutoMatrix *mat);
PlutoMatrix *pluto_matrix_product(const PlutoMatrix *mat1,
                                  const PlutoMatrix *mat2);
unsigned pluto_matrix_get_rank(const PlutoMatrix *mat);

void pluto_matrix_add_row(PlutoMatrix *mat, int pos);
void pluto_matrix_add_col(PlutoMatrix *mat, int pos);
void pluto_matrix_remove_row(PlutoMatrix *mat, unsigned pos);
void pluto_matrix_remove_col(PlutoMatrix *, unsigned);
void pluto_matrix_zero_row(PlutoMatrix *mat, unsigned pos);

void pluto_matrix_move_col(PlutoMatrix *mat, unsigned c1, unsigned c2);
void pluto_matrix_interchange_cols(PlutoMatrix *mat, unsigned c1, unsigned c2);
void pluto_matrix_interchange_rows(PlutoMatrix *mat, unsigned r1, unsigned r2);

void pluto_matrix_negate_row(PlutoMatrix *mat, unsigned pos);
void pluto_matrix_add(PlutoMatrix *mat1, const PlutoMatrix *mat2);

int64_t pluto_lcm(int64_t a, int64_t b);
int64_t pluto_gcd(int64_t a, int64_t b);

void pluto_affine_function_print(FILE *fp, int64_t *func, unsigned ndims,
                                 const char **vars);
char *pluto_affine_function_sprint(int64_t *func, unsigned ndims,
                                   const char **vars);

bool are_pluto_matrices_equal(PlutoMatrix *mat1, PlutoMatrix *mat2);

int pluto_vector_is_parallel(PlutoMatrix *mat1, unsigned r1, PlutoMatrix *mat2,
                             unsigned r2);
int pluto_vector_is_normal(PlutoMatrix *mat1, unsigned r1, PlutoMatrix *mat2,
                           unsigned r2);

void mpz_set_sll(mpz_t n, long long sll);

#if defined(__cplusplus)
}
#endif

#endif
