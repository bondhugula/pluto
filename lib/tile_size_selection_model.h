#ifndef TILESIZESELECTIONMODEL_H
#define TILESIZESELECTIONMODEL_H

#include "pluto/pluto_internal.h"

#if defined(__cplusplus)
extern "C" {
#endif

/// C wrapper around the tile size selection model. Tile sizes for scalar
/// dimensions in the input band are set to 42; the rest are inferred from the
/// tile size selection model.
void find_tile_sizes(Band *band, PlutoProg *prog, int *tile_sizes);

#if defined(__cplusplus)
}
#endif

#endif // TILESIZESELECTIONMODEL_H
