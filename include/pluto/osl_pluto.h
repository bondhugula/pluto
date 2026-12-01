/*
 * libpluto OpenSCoP interface.
 *
 * This file is part of libpluto.
 */
#ifndef _OSL_PLUTO_H_
#define _OSL_PLUTO_H_

#include "osl/extensions/loop.h"
#include "osl/scop.h"
#include "pluto/pluto.h"

#if defined(__cplusplus)
extern "C" {
#endif

/// Run the whole Pluto pipeline on `scop' (options are validated first). The
/// scop is updated in place with the new scattering and loop information and
/// returned. Returns NULL on failure, leaving the scop untouched.
osl_scop_p pluto_schedule_osl(osl_scop_p scop, PlutoContext *context);

/// Build a PlutoProg from `scop'. Options must have been validated first (see
/// pluto_options_validate) as they drive dependence analysis.
PlutoProg *osl_scop_to_pluto_prog(osl_scop_p scop, PlutoContext *context);

/// Write the transformations of a scheduled `prog' back into `scop'
/// (scattering, loop and unroll information).
void pluto_populate_scop(osl_scop_p scop, PlutoProg *prog,
                         PlutoContext *context);

/// Loops of a scheduled `prog' that are marked vectorizable, as an osl_loop
/// list (NULL if there are none).
osl_loop_p pluto_get_vector_loop_list(const PlutoProg *prog);

/// Parallel loops of a scheduled `prog' as an osl_loop list (NULL if there are
/// none). `vloopsfound' tells whether vector loops were found.
osl_loop_p pluto_get_parallel_loop_list(const PlutoProg *prog, int vloopsfound);

#if defined(__cplusplus)
}
#endif

#endif // _OSL_PLUTO_H_
