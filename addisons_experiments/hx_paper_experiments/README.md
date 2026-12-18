# HX paper experiments

Two standalone drivers share the additive HX implementation in
`hx_common.hpp`. The original `hx_paper` measures the stress preconditioner.
[The mixed cantilever example](cantilever.md) solves for stress and
displacement with MINRES. Both use the MFEM library directly.

## Problem and preconditioner

The operator is \(a(\sigma,\eta)=(A\sigma,\eta)+(\operatorname{div}\sigma,
\operatorname{div}\eta)\) on all of \(\Sigma_h\) (no boundary conditions), with
a constant compliance \(A\). With \(c=\operatorname{tr}(A)/3\), the preconditioner is

\[
B=\omega R+\Pi L_S^{-1}\Pi^T+J L_Q^{-1}J^T .
\]

| Term | Definition |
|---|---|
| \(R\) | Jacobi or exact solves on vertex stars (`macro`) using the assembled system matrix for \(a\) |
| \(S_h\), \(\Pi\) | continuous \(P_k\) symmetric tensors \((xx,xy,yy)\); canonical stress interpolant |
| \(L_S\) | \(c(z,w)+(\nabla z,\nabla w)\), Frobenius products |
| \(Q_h\), \(J\) | HCT (JM) or Argyris (HZ, AW); Airy map, an exact inclusion |
| \(L_Q\) | full \(H^2\) norm \((A\,\mathrm{airy}\,\phi,\mathrm{airy}\,\psi)+c\,[(\phi,\psi)+(\nabla\phi,\nabla\psi)]\), \(c=\operatorname{tr}(A)/3\); nonsingular, no gauge |

\(\omega\) multiplies only \(R\). For \(A=\tau I\), the smoother uses
\(D+\tau M\), where \(D\) is the div-div matrix and \(M\) is the stress
mass matrix. On every auxiliary level, \(\tau\) weights only the mass term
in \(L_S\) and all three terms in \(L_Q=\tau\|\cdot\|_{H^2}^2\). The first
term is \(J^TM_AJ\), the system form on Airy stresses (since
\(\operatorname{div}\circ\mathrm{airy}=0\)); with it alone, \(J L_Q^{-1}J^T\)
would be the exact \(a\)-orthogonal projection onto \(\ker\operatorname{div}\)
on a simply connected domain, but it is singular on affine potentials. The
lower-order terms make \(L_Q\) nonsingular at the price of that exactness. On
a domain with holes, three divergence-free modes per hole are not Airy
stresses; they are deliberately left to the smoother. The hole count is
printed to stderr.

| `-e` | \(\Sigma_h\) | \(Q_h\) | \(P_k\subset\Sigma_h\) (so \(\Pi\) is the inclusion) for |
|---|---|---|---|
| `jm` | JM, split-vertex basis | HCT | \(k=1\) |
| `hz` | Hu–Zhang \(P_3\) | Argyris | \(k\le 3\) |
| `aw` | Arnold–Winther (24 DOFs) | Argyris | \(k\le 2\) |

For larger \(k\), \(\Pi\) uses the element DOFs: Cartesian vertex values
(HZ/AW), constant and linear nn/nt edge moments, and cell moments of the
double-Piola pullback. JM in the split-vertex basis uses the same moment
interpolant, expressed in that basis. The JM basis affects only Jacobi.

**Auxiliary solves.** `-aux exact` uses UMFPACK on the finest mesh. `-aux gmg`
uses one V-cycle on the hierarchy: input mesh (UMFPACK), then `-r` uniform
refinements. Level operators are rediscretized. Smoothing is `-gs n` forward
Gauss–Seidel sweeps going down and `n` backward sweeps going up, so the cycle is
symmetric. Prolongation is MFEM's transfer: nested for \(S_h\), DOF
interpolation with averaging for the non-nested HCT/Argyris spaces.

**Compliance** (`-A`): Mandel coordinates \((\sigma_{xx},\sigma_{yy},
\sqrt2\sigma_{xy})\), where the identity tensor is the identity matrix. Pass one
number \(\tau\) for \(\tau I\), or nine row-major entries. Nonsymmetric or
indefinite input is rejected. The mass weight in \(L_S\) and the lower-order
weight in \(L_Q\) are both
\(\operatorname{tr}(A)/3\), which is \(\tau\) for \(A=\tau I\).

**Meshes:** straight-sided, conforming, connected triangle meshes (the hole
count assumes one component). All of the elements require affine maps.

## Measurements

- **PCG:** MFEM CG starts from zero and uses `-tol` relative to the initial
  \(B\)-norm of the residual. We draw \(b\sim\mathcal N(0,K)\), where \(K\)
  is the assembled stress matrix, by applying each element's Cholesky factor
  to an independent standard Gaussian vector and assembling the resulting loads
  (seed `-seed`). This makes the initial error isotropic in the energy inner
  product.
- **Lanczos:** Ritz extremes of \(BA\) in the \(A\)-inner product, with full
  reorthogonalization (stores every Lanczos vector). Stops at `-lmaxit` steps,
  on breakdown, or when \(\kappa\) changes by at most `-ltol` (relative) over
  the last `-lwin` steps. Ritz values are inner bounds, so \(\kappa\) is a lower
  estimate. `-lmaxit 0` disables it; `-no-pcg` disables PCG.
- **Dimensions:** full vector sizes of \(\Sigma_h\), \(S_h\) (3 components),
  and \(Q_h\) on the finest mesh.

Output is one CSV row (header unless `-no-header`): `element, mesh,
refinements, ne, h_max, degree, compliance, smoother, damping, aux, gs_sweeps,
n_sigma, n_s, n_q, pcg_tol, pcg_its, pcg_converged, lambda_min, lambda_max,
kappa, lanczos_steps`. Disabled measurements leave empty fields.

`-check` also verifies that the seminorm part of \(L_Q\) equals \(J^TM_AJ\),
\(J^TDJ=0\) (relative to the Airy seminorm matrix for \(A/c\)), the
lower-order terms of \(L_Q\) on \(1, x-x_0, y-y_0\) against
exact integrals (to \(10^{-6}\): the affine coefficients come from an
ill-conditioned point-pinned solve), and symmetry and positivity of \(B\) on
random vectors, and exits with status 3 on failure.

## Build and run

```sh
cmake --build build-hx --target mfem -j 4          # from the repository root
cmake -S addisons_experiments/hx_paper_experiments \
      -B addisons_experiments/hx_paper_experiments/build -DMFEM_DIR="$PWD/build-hx"
cmake --build addisons_experiments/hx_paper_experiments/build -j 4
ctest --test-dir addisons_experiments/hx_paper_experiments/build --output-on-failure

cd addisons_experiments/hx_paper_experiments/build
./hx_paper -m ../../../data/inline-tri.mesh -r 4 -e jm -k 1 -A 1e-3 \
           -s macro -w 0.5 -aux gmg -gs 2
```

## Tables

`tables/Makefile` runs the experiments and formats the tables. Set `MFEM_DIR`
to a Make build containing `config/config.mk` and `libmfem.a` with SuiteSparse
enabled, or to a CMake build (default `build-hx`). For a Make build in the
repository root, set `run` to an absolute output directory and run the
following from the root with `pdflatex` on the path.

```sh
make -C addisons_experiments/hx_paper_experiments/tables -j4 \
     MFEM_DIR="$PWD" BUILD_DIR="${run:?}/build" OUT="$run/tables" \
     element_table tau_table cantilever_table
```

With a CMake build, build the driver first or use the default target for all
tables.

```sh
cd addisons_experiments/hx_paper_experiments/tables
make -j4        # MFEM_DIR=... and BUILD_DIR=... override the defaults
make tau_table  # or one table
```

All three stress elements use continuous piecewise linear symmetric tensors
for \(S_h\), so \(\Pi\) is an inclusion in every case. The tables use compliance
\(A=\tau I\), vertex stars with \(\omega=1/3\), PCG tolerance \(10^{-8}\),
and 700 Lanczos steps with tolerance-based stopping disabled. The
\(4\times4\) square uses 150 steps because the matrices have only 320 to 587
rows and long runs can lose numerical orthogonality at \(\tau=10^{-6}\).

| Table | Mesh and levels | Solves | Columns |
|---|---|---|---|
| `element_table` | unit square, \(n_x=4,\dots,128\) | exact and GMG (3 GS sweeps), \(\tau=1\) | \(\kappa\), iterations, dimensions |
| `tau_table` | unit square, \(n_x=4,\dots,128\) | GMG (3 GS sweeps), \(\tau=10^{-6},10^{-3},1,10^3,10^6\) | \(\kappa\), iterations per \(\tau\) |
| `cantilever_table` | `cantilever_topopt_tri_nobdr`, unrefined | exact, \(\tau=1\) | iterations, \(\kappa\), \(\dim\Sigma_h\) |

The unit square is `meshes/unit-square-4x4.mesh`. The cantilever mesh is
`meshes/cantilever_topopt_tri.mesh` with its boundary section removed; it has
6 holes, so 18 divergence-free modes are not Airy stresses.

Runs are cached in `output/tables/runs/<mesh>/<element>-<aux>-r<level>-tau<tau>.csv`
(plus stderr logs) and shared between tables. Make regenerates runs when the
driver, mesh, or Makefile changes. Use a fresh `OUT` when overriding solver
settings on the command line.
Each table gets
`output/tables/<table>/`: `results.csv`, `<table>.tex` (a tabular needing
booktabs, multirow, graphicx, and siunitx), and `<table>_preview.pdf`.
The paper uses `element_table.tex` as `multigrid_table.tex` and
`cantilever_table.tex` as `topopt_table.tex`. The name `tau_table.tex` is the
same in both places.
