// DDVCS Compton form factors: PineAPFEL grids and FK tables against APFEL++.
#include <apfel/apfelxx.h>
#include <pineapfel/pineapfel.h>
#include <pineappl_capi.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

// Toy GPDs: x * H(x, xi), with antiquarks defined as -H(-x, xi). Charm is
// different from zero also below threshold.
static double toy_gpd(int pid, double x, double xi) {
    const double w = (1 - x) * (1 - x) * (1 + x);
    switch (pid) {
    case 21: return w * (1 + xi * x);
    case 1 : return x * w * std::exp(-std::pow(x - xi, 2));
    case -1: return -0.3 * x * w * std::exp(-std::pow(x + xi, 2));
    case 2 : return 2 * x * w * (1 + xi);
    case -2: return 0.2 * x * x * w;
    case 3 : return 0.1 * x * w;
    case -3: return 0.05 * x * w;
    case 4 : return 0.3 * x * w;
    case -4: return 0.1 * x * w;
    default: return 0;
    }
}

struct GpdState {
    double xi;
};

extern "C" double xfx(int32_t pid, double x, double /*q2*/, void *state) {
    return x < 1 ? toy_gpd(pid, x, static_cast<GpdState *>(state)->xi) : 0;
}

extern "C" double alphas(double q2, void *state) {
    return static_cast<apfel::TabulateObject<double> *>(state)->Evaluate(
        std::sqrt(q2));
}

// Convolute each bin with the GPDs at its own value of xi
static std::vector<double> convolve(const pineappl_grid *grid,
    apfel::TabulateObject<double>                       &as,
    const bool                                          *order_mask = nullptr) {
    const std::size_t   n = pineappl_grid_bin_count(grid);
    std::vector<double> xi(n), res(n), all(n);
    pineappl_grid_bin_limits_left(grid, 2, xi.data());
    for (std::size_t i = 0; i < n; i++) {
        if (std::find(xi.begin(), xi.begin() + i, xi[i]) != xi.begin() + i)
            continue;
        GpdState state{xi[i]};
        void    *states[1] = {&state};
        pineappl_grid_convolve(grid,
            xfx,
            alphas,
            states,
            &as,
            order_mask,
            nullptr,
            nullptr,
            0,
            nullptr,
            all.data());
        for (std::size_t j = i; j < n; j++)
            if (xi[j] == xi[i]) res[j] = all[j];
    }
    return res;
}

int main() {
    apfel::SetVerbosityLevel(0);
    int        failures = 0;
    const auto check = [&](const std::string &what, double diff, double tol) {
        const bool ok = diff < tol; // false for NaN
        std::printf("  %-44s max. rel. diff. %.1e %s\n",
            what.c_str(),
            diff,
            ok ? "OK" : "FAIL");
        if (!ok) failures++;
    };

    auto def        = pineapfel::load_grid_def("runcards/grid_ddvcs.yaml");
    auto theory     = pineapfel::load_theory_card("runcards/theory.yaml");
    auto op_card    = pineapfel::load_operator_card("runcards/operator.yaml");
    // GPD evolution is available up to NLO
    theory.pert_ord = 1;
    // The comparison is independent of the density of the x grid
    op_card.xgrid   = {
        {20, 1e-3, 3},
        {20, 1e-1, 3},
        {10, 8e-1, 3}
    };

    const apfel::Grid g{
        {apfel::SubGrid{20, 1e-3, 3},
         apfel::SubGrid{20, 1e-1, 3},
         apfel::SubGrid{10, 8e-1, 3}}
    };
    const auto     &th  = theory.quark_thresholds;
    const auto     &tab = op_card.tabulation;
    apfel::AlphaQCD a{theory.alpha_qcd_ref, theory.q_ref, th, theory.pert_ord};
    apfel::TabulateObject<double>               as_tab{a,
        tab.n_points,
        tab.q_min,
        static_cast<double>(tab.n_steps),
        tab.interp_degree};
    const std::function<double(double const &)> as = [&](double const &mu) {
        return as_tab.Evaluate(mu);
    };
    const std::function<std::vector<double>(double const &)> charges =
        [](double const &) { return apfel::QCh2; };

    // GPDs in the QCD evolution basis at the initial scale and evolved
    const auto gpd0 = [](double x, double xi) {
        std::map<int, double> phys;
        for (int i = -6; i <= 6; i++)
            phys[i] = x < 1 ? toy_gpd(i == 0 ? 21 : i, x, xi) : 0;
        return apfel::PhysToQCDEv(phys);
    };
    using Dists = std::map<int, apfel::Distribution>;
    std::map<std::pair<double, double>, Dists> evolved; // (xi, Q2)
    for (const auto &bin : def.bins) {
        const double Q2 = bin.lower[0], xi = bin.lower[2];
        evolved.emplace(std::pair{xi, Q2},
            BuildDglap(
                apfel::InitializeGpdObjects(g, th, xi),
                [&](double const &x, double const &) { return gpd0(x, xi); },
                theory.mu0,
                theory.pert_ord,
                as)
                ->Evaluate(std::sqrt(Q2))
                .GetObjects());
    }

    using Init = std::function<apfel::StructureFunctionObjects(double const &,
        std::vector<double> const &)>;
    struct Case {
        std::string                                      name;
        pineapfel::Observable                            obs;
        pineapfel::CFFPart                               part;
        pineapfel::CFFRegion                             region;
        std::function<Init(const apfel::Grid &, double)> init;
    };
    using Obs = pineapfel::Observable;
    using Prt = pineapfel::CFFPart;
    using Reg = pineapfel::CFFRegion;
#define DDVCS_CASE(P, F, OBS, R)                                        \
    Case {                                                              \
        #P " " #OBS " " #R, Obs::OBS, Prt::P, Reg::R,                   \
            [&](const apfel::Grid &gr, double xi) -> Init {             \
                return apfel::Initialize##P##CFF##F##NCObjectsZM##R(gr, \
                    th,                                                 \
                    xi);                                                \
            }                                                           \
    }
    const std::vector<Case> cases{DDVCS_CASE(Re, 1, F1, SpaceLike),
        DDVCS_CASE(Im, 1, F1, SpaceLike),
        DDVCS_CASE(Re, L, FL, SpaceLike),
        DDVCS_CASE(Im, L, FL, SpaceLike),
        DDVCS_CASE(Re, 1, F1, TimeLike),
        DDVCS_CASE(Im, 1, F1, TimeLike),
        DDVCS_CASE(Re, L, FL, TimeLike),
        DDVCS_CASE(Im, L, FL, TimeLike)};
#undef DDVCS_CASE

    for (const auto &c : cases) {
        std::printf("\n--- DDVCS %s ---\n", c.name.c_str());
        def.observable         = c.obs;
        def.cff_part           = c.part;
        def.cff_region         = c.region;
        pineappl_grid *grid    = pineapfel::build_grid(def, theory, op_card);
        pineappl_grid *fktable = pineapfel::evolve(grid, theory, op_card);

        // Reference: APFEL++ with initial-scale and evolved GPDs
        std::map<double, Init> inits;
        const auto reference = [&](std::size_t i, int order, bool evolution) {
            const double Q2 = def.bins[i].lower[0], x = def.bins[i].lower[1],
                         xi = def.bins[i].lower[2];
            if (!inits.count(xi)) inits[xi] = c.init(g, xi);
            const auto dist = [&](double const &y, double const &) {
                if (!evolution) return gpd0(y, xi);
                std::map<int, double> f;
                for (const auto &[k, d] : evolved.at({xi, Q2}))
                    f[k] = d.Evaluate(y);
                return f;
            };
            return apfel::BuildStructureFunctions(inits.at(xi),
                dist,
                order,
                as,
                charges)
                .at(0)
                .Evaluate(x, std::sqrt(Q2));
        };
        const auto max_diff =
            [&](const std::vector<double> &res, int order, bool evolution) {
                double diff = res.size() == def.bins.size() ? 0 : NAN;
                for (std::size_t i = 0; i < def.bins.size(); i++) {
                    const double ref = reference(i, order, evolution);
                    const double d   = std::abs(res[i] - ref);
                    diff = std::max(diff, ref == 0 ? d : d / std::abs(ref));
                }
                return diff;
            };

        const bool lo[2] = {true, false};
        check("grid, LO",
            max_diff(convolve(grid, as_tab, lo), 0, false),
            1e-10);
        check("grid, NLO", max_diff(convolve(grid, as_tab), 1, false), 1e-10);
        check("FK table, NLO",
            max_diff(convolve(fktable, as_tab), 1, true),
            1e-10);

        pineappl_grid_delete(grid);
        pineappl_grid_delete(fktable);
    }

    // Requests that must be refused rather than producing wrong grids
    std::printf("\n--- DDVCS unsupported requests ---\n");
    const auto refused = [&](const std::string           &what,
                             const std::function<void()> &request) {
        bool thrown = false;
        try {
            request();
        } catch (const std::runtime_error &) { thrown = true; }
        std::printf("  %-44s %s\n", what.c_str(), thrown ? "OK" : "FAIL");
        if (!thrown) failures++;
    };
    const auto refused_def =
        [&](const std::string                               &what,
            const std::function<void(pineapfel::GridDef &)> &change) {
            refused(what, [&] {
                pineapfel::GridDef bad = def;
                change(bad);
                pineappl_grid_delete(
                    pineapfel::build_grid(bad, theory, op_card));
            });
        };
    refused_def("F2", [](auto &d) { d.observable = Obs::F2; });
    refused_def("CC", [](auto &d) { d.current = pineapfel::Current::CC; });
    refused_def("NNLO", [](auto &d) { d.orders.push_back({2, 0, 0, 0, 0}); });
    refused_def("polarized",
        [](auto &d) { d.convolution_types = {PINEAPPL_CONV_TYPE_POL_PDF}; });
    refused_def("missing xi", [](auto &d) {
        d.bins[0].lower.pop_back();
        d.bins[0].upper.pop_back();
    });
    refused_def("duplicate point", [](auto &d) { d.bins[1] = d.bins[0]; });
    refused_def("F1 in DIS", [](auto &d) {
        d.process    = pineapfel::ProcessType::DIS;
        d.observable = Obs::F1;
    });
    {
        pineappl_grid *grid = pineapfel::build_grid(def, theory, op_card);
        refused("NNLO evolution", [&] {
            auto bad     = theory;
            bad.pert_ord = 2;
            pineappl_grid_delete(pineapfel::evolve(grid, bad, op_card));
        });
        refused("QCD+QED evolution", [&] {
            auto bad = theory;
            bad.qed  = true;
            pineappl_grid_delete(pineapfel::evolve(grid, bad, op_card));
        });
        pineappl_grid_delete(grid);
    }

    std::printf("\n=== Summary: %d failures ===\n", failures);
    std::printf(failures > 0 ? "TEST FAILED\n" : "TEST PASSED\n");
    return failures > 0 ? 1 : 0;
}
