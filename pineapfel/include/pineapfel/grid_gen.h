#pragma once

#include <pineappl_capi.h>

#include <cstdint>
#include <string>
#include <vector>

namespace pineapfel {

enum class ProcessType { DIS, SIDIS, SIA, DDVCS };
enum class Observable { F2, FL, F3, F1 };
enum class Current { NC, CC };
enum class CCSign { Plus, Minus };
enum class MassScheme { ZM, FFN, MassiveZero, FONLL };
// DDVCS only: real/imaginary part of the Compton form factor and sign of Q²
// (SpaceLike: Q² > 0, TimeLike: Q² < 0).
enum class CFFPart { Re, Im };
enum class CFFRegion { SpaceLike, TimeLike };

struct OrderDef {
    uint8_t alpha_s, alpha, log_xir, log_xif, log_xia;
};

struct ChannelDef {
    std::vector<std::vector<int>>
                        pid_combinations; // nb_convolutions PIDs per combo
    std::vector<double> factors;          // one per combination
};

struct BinDef {
    std::vector<double> lower; // one value per dimension
    std::vector<double> upper;
};

// Specifies that one convolution slot should be folded in with a given PDF set.
// Applied in order after the grid is built; each entry reduces the convolution
// count by one. The `index` refers to the convolution slot *before* any
// preceding fix steps are applied.
struct FixConvolutionDef {
    std::size_t index;            // convolution index to fix (0-based)
    std::string pdf_set;          // NeoPDF set name
    int         pdf_member = 0;   // NeoPDF member index
    double      xi         = 1.0; // scale variation factor passed to PineAPPL
};

struct GridDef {
    std::string                     source_path;
    std::string                     raw_yaml;
    ProcessType                     process;
    Observable                      observable  = Observable::F2;
    Current                         current     = Current::NC;
    CCSign                          cc_sign     = CCSign::Plus;
    MassScheme                      mass_scheme = MassScheme::ZM;
    CFFPart                         cff_part    = CFFPart::Re;
    CFFRegion                       cff_region  = CFFRegion::SpaceLike;
    pineappl_pid_basis              pid_basis;
    std::vector<int>                hadron_pids;
    std::vector<pineappl_conv_type> convolution_types;
    std::vector<OrderDef>           orders;
    std::vector<ChannelDef>         channels;
    std::vector<BinDef>             bins;            // one BinDef per bin
    std::vector<double>             normalizations;  // one per bin
    std::vector<FixConvolutionDef> fix_convolutions; // optional post-build step
};

GridDef                 load_grid_def(const std::string &path);
std::vector<ChannelDef> derive_channels(ProcessType process,
    Observable                                      observable,
    Current                                         current,
    CCSign                                          cc_sign,
    int                                             nf_max);
pineappl_grid          *create_grid(const GridDef &def);
void                    set_subgrid(pineappl_grid *grid,
                       std::size_t                 bin,
                       std::size_t                 order,
                       std::size_t                 channel,
                       std::vector<double>        &node_values,
                       std::vector<double>        &subgrid_array,
                       std::vector<std::size_t>   &shape);

} // namespace pineapfel
