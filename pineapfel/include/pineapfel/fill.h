#pragma once

#include <pineapfel/cards.h>
#include <pineapfel/grid_gen.h>
#include <pineappl_capi.h>

#include <apfel/sidisbuilder.h>

namespace pineapfel {

// Build and fill a PineAPPL grid with APFEL++ coefficient functions.
// Supports DIS, SIA, and SIDIS processes with NC and CC currents in
// the zero-mass scheme, and the DDVCS Compton form factors F1 and FL.
pineappl_grid *build_grid(const GridDef &grid_def,
    const TheoryCard                    &theory,
    const OperatorCard                  &op_card);

// Overload for SIDIS: accepts pre-built NNLO objects to avoid a
// second call to InitializeSidisObjects in callers that already
// hold one (e.g. tests comparing against BuildSidisG1/FT directly).
// For non-SIDIS grids the extra argument is ignored.
pineappl_grid *build_grid(const GridDef &grid_def,
    const TheoryCard                    &theory,
    const OperatorCard                  &op_card,
    const apfel::SidisNNLOObjects       &prebuilt_sobj);

} // namespace pineapfel
