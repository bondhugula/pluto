#ifndef _OSL_PLUTO_H_
#define _OSL_PLUTO_H_

#include "osl/extensions/loop.h"
#include "osl/scop.h"

typedef struct plutoContext PlutoContext;
typedef struct plutoProg PlutoProg;

#if defined(__cplusplus)
extern "C" {
#endif

osl_scop_p pluto_schedule_osl(osl_scop_p scop, PlutoContext *context);

PlutoProg *osl_scop_to_pluto_prog(osl_scop_p scop, PlutoContext *context);

void pluto_populate_scop(osl_scop_p scop, PlutoProg *prog,
                         PlutoContext *context);

osl_loop_p pluto_get_vector_loop_list(const PlutoProg *prog);
osl_loop_p pluto_get_parallel_loop_list(const PlutoProg *prog, int vloopsfound);

#if defined(__cplusplus)
}
#endif

#endif // _OSL_PLUTO_H_
