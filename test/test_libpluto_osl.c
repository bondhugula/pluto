/*
 * Tests for the libpluto OpenSCoP interface (pluto/osl_pluto.h).
 *
 * Usage: test_libpluto_osl <scop> <empty scop>
 * where <scop> is test/simple-case-computation.scop and <empty scop> is
 * test/simple-case-verification.scop (a SCoP with no statements).
 *
 * This file is part of libpluto.
 */
#include <stdio.h>
#include <stdlib.h>

#include "osl/extensions/arrays.h"
#include "osl/extensions/loop.h"
#include "osl/extensions/pluto_unroll.h"
#include "osl/scop.h"
#include "pluto/osl_pluto.h"
#include "pluto/pluto.h"

static osl_scop_p read_scop(const char *path) {
  FILE *fp = fopen(path, "r");
  if (!fp) {
    fprintf(stderr, "Cannot open %s\n", path);
    exit(1);
  }
  osl_scop_p scop = osl_scop_read(fp);
  fclose(fp);
  if (!scop) {
    fprintf(stderr, "Cannot read a scop from %s\n", path);
    exit(1);
  }
  return scop;
}

/// Print the iterators of the loops in `loops' marked with `directive', each
/// followed by its private variables, if any.
static void print_loops(const char *what, osl_loop_p loops, int directive) {
  printf("%s:", what);
  for (osl_loop_p loop = loops; loop; loop = loop->next) {
    if (!(loop->directive & directive))
      continue;
    printf(" %s", loop->iter);
    if (loop->private_vars)
      printf(" private(%s)", loop->private_vars);
  }
  printf("\n");
}

/// Print the loops of the <pluto_unroll> extension of `scop', each followed by
/// its unroll factor.
static void print_unroll_loops(osl_scop_p scop) {
  printf("unroll loops:");
  osl_pluto_unroll_p loop =
      osl_generic_lookup(scop->extension, OSL_URI_PLUTO_UNROLL);
  for (; loop; loop = loop->next)
    printf(" %s%s %u", loop->iter, loop->jam ? " jam" : "", loop->factor);
  printf("\n");
}

// Whole pipeline in one call: the scop gets new scatterings, a <loop> extension
// listing its parallel loops and a <pluto_unroll> one listing the loops to
// unroll-jam.
// CHECK-LABEL: *** TEST CASE test_schedule_osl ***
// CHECK: T(S1): (vi_1, vi_0, 0)
// CHECK: T(S2): (vi_0, vi_0, 1)
// CHECK: pluto_schedule_osl: scop updated
// CHECK: parallel loops: t1 private(lbv, ubv,t2,t3,t4,t5){{$}}
// CHECK: unroll loops: t3 jam 8{{$}}
static void test_schedule_osl(const char *path, PlutoContext *context) {
  printf("\n\n*** TEST CASE test_schedule_osl ***\n\n");

  osl_scop_p scop = read_scop(path);
  osl_scop_p ret = pluto_schedule_osl(scop, context);
  if (ret != scop) {
    printf("pluto_schedule_osl: failed\n");
    osl_scop_free(scop);
    return;
  }
  printf("pluto_schedule_osl: scop updated\n");

  osl_loop_p loops = osl_generic_lookup(scop->extension, OSL_URI_LOOP);
  print_loops("parallel loops", loops, OSL_LOOP_DIRECTIVE_PARALLEL);
  print_unroll_loops(scop);

  osl_scop_free(scop);
}

// The same pipeline driven step by step through a PlutoProg.
// CHECK-LABEL: *** TEST CASE test_osl_prog_api ***
// CHECK: T(S1): (vi_1, vi_0, 0)
// CHECK: T(S2): (vi_0, vi_0, 1)
// CHECK: vector loops: t4
// CHECK: parallel loops: t1 private(lbv, ubv,t2,t3,t4,t5){{$}}
// CHECK: scattering dims of S1: 5
static void test_osl_prog_api(const char *path, PlutoContext *context) {
  printf("\n\n*** TEST CASE test_osl_prog_api ***\n\n");

  osl_scop_p scop = read_scop(path);
  if (!pluto_options_validate(context->options)) {
    printf("Invalid options!\n");
  }

  PlutoProg *prog = osl_scop_to_pluto_prog(scop, context);
  if (pluto_schedule_prog(prog)) {
    printf("Scheduling failed!\n");
  }

  osl_loop_p vloops = pluto_get_vector_loop_list(prog);
  print_loops("vector loops", vloops, OSL_LOOP_DIRECTIVE_VECTOR);
  osl_loop_p ploops = pluto_get_parallel_loop_list(prog, vloops != NULL);
  print_loops("parallel loops", ploops, OSL_LOOP_DIRECTIVE_PARALLEL);
  osl_loop_free(vloops);
  osl_loop_free(ploops);

  pluto_populate_scop(scop, prog, context);
  printf("scattering dims of S1: %d\n",
         scop->statement->scattering->nb_output_dims);

  pluto_prog_free(prog);
  osl_scop_free(scop);
}

// No loop is marked for unroll-jam when it is disabled.
// CHECK-LABEL: *** TEST CASE test_schedule_osl_no_unrolljam ***
// CHECK: unroll loops:{{$}}
static void test_schedule_osl_no_unrolljam(const char *path,
                                           PlutoContext *context) {
  printf("\n\n*** TEST CASE test_schedule_osl_no_unrolljam ***\n\n");

  int unrolljam = context->options->unrolljam;
  context->options->unrolljam = 0;
  osl_scop_p scop = read_scop(path);
  if (!pluto_schedule_osl(scop, context))
    printf("pluto_schedule_osl: failed\n");
  print_unroll_loops(scop);
  osl_scop_free(scop);
  context->options->unrolljam = unrolljam;
}

// Without an <arrays> extension, accesses are named after their array id.
// CHECK-LABEL: *** TEST CASE test_schedule_osl_no_arrays ***
// CHECK: unroll loops: t3 jam 8{{$}}
static void test_schedule_osl_no_arrays(const char *path,
                                        PlutoContext *context) {
  printf("\n\n*** TEST CASE test_schedule_osl_no_arrays ***\n\n");

  osl_scop_p scop = read_scop(path);
  osl_generic_remove(&scop->extension, OSL_URI_ARRAYS);
  if (!pluto_schedule_osl(scop, context))
    printf("pluto_schedule_osl: failed\n");
  print_unroll_loops(scop);
  osl_scop_free(scop);
}

// A scop without statements is rejected and left untouched.
// CHECK-LABEL: *** TEST CASE test_schedule_osl_empty ***
// CHECK: pluto_schedule_osl: NULL
static void test_schedule_osl_empty(const char *path, PlutoContext *context) {
  printf("\n\n*** TEST CASE test_schedule_osl_empty ***\n\n");

  osl_scop_p scop = read_scop(path);
  osl_scop_p ret = pluto_schedule_osl(scop, context);
  printf("pluto_schedule_osl: %s\n", ret ? "non-NULL" : "NULL");
  osl_scop_free(scop);
}

int main(int argc, char **argv) {
  if (argc != 3) {
    fprintf(stderr, "Usage: %s <scop> <empty scop>\n", argv[0]);
    return 1;
  }

  PlutoContext *context = pluto_context_alloc();
  PlutoOptions *options = context->options;
  options->tile = 1;
  options->parallel = 1;

  test_schedule_osl(argv[1], context);
  test_osl_prog_api(argv[1], context);
  test_schedule_osl_no_unrolljam(argv[1], context);
  test_schedule_osl_no_arrays(argv[1], context);
  test_schedule_osl_empty(argv[2], context);

  pluto_context_free(context);
  return 0;
}
