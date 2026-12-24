#pragma once

#include <pineapfel/cards.h>
#include <pineappl_capi.h>

namespace pineapfel {

// Metadata key set by build_grid() on grids to be convoluted with GPDs.
// PineAPPL has no GPD convolution type, so these grids are labelled as
// UNPOL_PDF and evolve() relies on this key to select the GPD evolution
// kernels.
inline constexpr const char *kEvolutionKey = "pineapfel:evolution";
inline constexpr const char *kEvolutionGPD = "GPD";

// Evolve a PineAPPL grid into an FK table. Grids tagged as GPD are evolved with
// the GPD kernels, separately for each value of the skewness xi (third bin
// dimension); the bin order of the grid is preserved.
pineappl_grid               *evolve(pineappl_grid *grid,
                  const TheoryCard                &theory,
                  const OperatorCard              &op_card);

} // namespace pineapfel
