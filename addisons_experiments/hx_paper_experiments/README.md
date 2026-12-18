# HX paper experiments

Two standalone drivers share the additive HX implementation in
`hx_common.hpp`. The original `hx_paper` measures the stress preconditioner.
[The mixed cantilever example](cantilever.md) solves for stress and
displacement with MINRES. Both use the MFEM library directly.

## Problem and preconditioner

The operator is \(a(\sigma,\eta)=(A\sigma,\eta)+(\operatorname{div}\sigma,
\operatorname{div}\eta)\) on all of \(\Sigma_h\) (no boundary conditions), with
an elementwise constant compliance \(A\). With \(c=\operatorname{tr}(A)/3\) on
each element, the preconditioner is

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
\(D+M_{\tau}\), where \(D\) is the div-div matrix and \(M_{\tau}\) is the
stress mass matrix weighted by \(\tau\). On every auxiliary level, the local
\(\tau\) weights only the mass term in \(L_S\) and all three terms in \(L_Q\). The first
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
Use `-ti` (`--tau-inclusions`) to override the compliance on element attribute
2 with \(\tau_2 I\), where \(\tau_2>0\). The override requires attribute 2.
Without it, `-A` applies everywhere.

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
kappa, lanczos_steps, tau_inclusions`. The last field is empty for a uniform
compliance specified only through `-A`. Disabled measurements leave empty fields.

`-check` compares the elementwise system with a separate assembly using
material markers. It checks that the seminorm part of \(L_Q\) equals
\(J^TM_AJ\) and that \(DJ=0\) for the div-div matrix \(D\), scaling by
the product of the maximum absolute entries of \(D\) and \(J\).
It compares the lower-order terms of \(L_Q\) on
\(1, x-x_0, y-y_0\) with exact weighted integrals to \(10^{-6}\) and checks
symmetry and positivity of \(B\) on random vectors. It exits with status 3
on failure.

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

With a SuiteSparse-enabled in-tree MFEM Make build, run the following from
the repository root. Set `run` to an absolute project scratch directory.

~~~sh
make -C addisons_experiments/hx_paper_experiments -j4 \
  MFEM_DIR="$PWD" BUILD_DIR="$run/build" OUT="$run/tables"
~~~

The default target writes four LaTeX tabulars and their CSVs directly to
`OUT`. Each table name without .tex is also a Make target.

| Table | Study |
|---|---|
| multigrid_table.tex | Unit square, 4 to 128 cells per side, exact and GMG auxiliary solves at tau = 1 |
| tau_table.tex | Same meshes with GMG and five weights from 1e-6 to 1e6 |
| disc_table.tex | Four-level GMG on the fitted disk, 276 to 17,664 triangles |
| elasticity_table.tex | Three-level GMG on the remeshed cantilever, 5,480 to 87,680 triangles |

All three stress elements
use continuous P1 symmetric tensors and damping 1/3. Lanczos uses 700 steps,
except on the 4 by 4 grid where 150 steps avoid loss of orthogonality.
The disc uses compliance-weighted averaging of Argyris Hessians at new
interface vertices. The elasticity run uses two uniform refinements of
the [coarse cantilever](results/cantilever-three-level/README.md) and
all nine pairings of 1, 1000 and 1000000. The relative solver tolerance
is 1e-8. Individual runs are cached under `OUT/runs`.

Use `make drivers` to build only the two executables. The optional
`meshes/generate_disk.py` script regenerates the fitted disk mesh and
diagram with the Gmsh Python package.
