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
#include <assert.h>
#include <stdio.h>

#include "pluto/pluto_internal.h"

PlutoConstraints *pluto_constraints_union(const PlutoConstraints *cst1,
                                          const PlutoConstraints *cst2) {
  assert(0);
  return NULL;
}

PlutoConstraints *pluto_constraints_image(const PlutoConstraints *cst,
                                          const PlutoMatrix *func) {
  assert(0);
  return NULL;
}

PlutoConstraints *pluto_constraints_intersect(PlutoConstraints *cst1,
                                              const PlutoConstraints *cst2) {
  assert(0);
  return NULL;
}

PlutoConstraints *pluto_constraints_subtract(PlutoConstraints *cst1,
                                             const PlutoConstraints *cst2) {
  assert(0);
  return NULL;
}
