The evolution mode is controlled by the `QED` field in the theory card:

| Mode | `QED` | Basis size | DGLAP objects | Coupling |
|---|---:|---:|---|---|
| Pure QCD | `false` | 13 × 13 | `apfel::DglapObjects` | `apfel::AlphaQCD` |
| QCD+QED | `true` | 20 × 20 | `apfel::DglapObjectsQCDQED` | `apfel::AlphaQCDQED` |

In **QCD mode**, PineAPFEL supports three convolution types (determined automatically from the grid):

- `UNPOL_PDF` — unpolarised PDFs
- `POL_PDF` — longitudinally polarised PDFs
- `UNPOL_FF` — unpolarised fragmentation functions

Grids to be convoluted with GPDs (see [DDVCS](grid-creation.md#ddvcs)) are recognised by the
metadata key `pineapfel:evolution` and evolved with the unpolarised **GPD kernels**. These
depend on the skewness \(\xi\), so that the evolution is performed separately for each value
of \(\xi\) in the grid and the results are merged into a single FK table, with the bins in the
original order. GPD evolution is available in pure QCD up to NLO: the theory card must have
`PerturbativeOrder: 0` or `1`.

In **QCD+QED mode**, PineAPFEL currently supports:

- `UNPOL_PDF` — unpolarised PDFs with QED corrections
