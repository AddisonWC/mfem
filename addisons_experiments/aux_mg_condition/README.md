# Auxiliary multigrid condition numbers (HCT and Argyris)

Measures kappa(B L) for one multigrid cycle B on the Airy-potential operator L,
as configured in three places. Each driver `#include`s the original source with
`main` renamed, so it runs that code unchanged:

| Driver | Source | Kernel handling | Smoothing |
|---|---|---|---|
| `hx_paper_mg` | `hx_paper_experiments/hx_paper.cpp` (`AuxiliaryInverse`) | point gauge on every level | `-gs n` forward GS |
| `ex43_hx_mg` | `examples/ex43_hx.cpp` (`HXMultigrid`) | point gauge on every level | 1 forward GS |
| `biharmonic_mg` | `miniapps/solvers/biharmonic_gmg.cpp` | clamped boundary | 1 forward GS, V or W |
| `coarse_gauge_mg` | diagnostic variant, not used anywhere | kernel kept; gauge only in the coarse solve | `-gs n` forward GS |

`h2norm` replaces the potential operator by the full H^2 norm
(A airy phi, airy psi) + c[(phi,psi) + (grad phi, grad psi)] with no gauge, using
its own `H2NormIntegrator` (stock `DiffusionIntegrator` uses reference
gradients and is wrong for HCT/Argyris; `-mode check` shows this). Modes: `mg`
(V-cycle alone), `hx` (hx_paper's HX with `-form h2|airy`), `time` (fine-level
assembly), `check`. `-cheap` integrates the L2/H1 terms with the Airy rule
(exact on affine functions).

`galerkin_check` reports the spectrum of L_c^{-1} P^T L_f P (all ones for
Galerkin coarse operators). `mg_lanczos.hpp` is hx_paper's Lanczos with a
masked start vector, plus PCG to 1e-8.

```sh
cmake -S . -B build -DMFEM_DIR=$PWD/../../build-hx -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
OPENBLAS_NUM_THREADS=1 xargs -P 6 -I{} sh -c '{} 2>/dev/null' < output/commands.txt
OPENBLAS_NUM_THREADS=1 xargs -P 8 -I{} sh -c '{} 2>/dev/null' < output/cg_commands.txt
```

Results: `output/results.csv` (the three configurations), `output/coarse_gauge.csv`
(the variant), `output/hx_paper_gs1.csv` (full hx_paper HX with `-aux gmg -gs 1`),
`output/ex43_hx_iterations.csv` (ex43_hx PCG iterations, tol 1e-10),
`output/h2norm.csv` (H^2 norm, full quadrature: mg and hx, beta = 1),
`output/h2cheap_coeff.csv` (cheap quadrature, r = 3, beta = 1e-2 and 1e-4, c = 1 or beta),
`output/h2norm_assembly_time.csv`, `output/h2cheap_assembly_time.csv`.
Commands: `output/h2_commands.txt`, `output/h2cheap_commands.txt`, `output/labeled.sh`.
