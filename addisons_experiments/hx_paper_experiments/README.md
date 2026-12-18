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

`tables/Makefile` runs the experiments and formats the tables. Set `MFEM_DIR`
to a Make build containing `config/config.mk` and `libmfem.a` with SuiteSparse
enabled, or to a CMake build. The default is the in-tree Make build when
configured and `build-hx` otherwise. To reproduce both two-material studies,
set `run` to an absolute output directory and run the following from the
repository root with `pdflatex` on the path.

```sh
make -C addisons_experiments/hx_paper_experiments/tables -j4 \
     MFEM_DIR="$PWD" BUILD_DIR="${run:?}/build" OUT="$run/tables" \
     disk_table elasticity_table
```

These targets each produce an exact and a multigrid table. The default
target also generates the two unit-square tables. Individual table targets
are listed below.

```sh
cd addisons_experiments/hx_paper_experiments/tables
make -j4        # MFEM_DIR=... and BUILD_DIR=... override the defaults
make tau_table  # or one table
```

All three stress elements use continuous piecewise linear symmetric tensors
for \(S_h\), so \(\Pi\) is an inclusion in every case. The stress studies use compliance
\(A=\tau I\), vertex stars with \(\omega=1/3\), PCG tolerance \(10^{-8}\),
and 700 Lanczos steps with tolerance-based stopping disabled. The
\(4\times4\) square uses 150 steps because the matrices have only 320 to 587
rows and long runs can lose numerical orthogonality at \(\tau=10^{-6}\).

| Table | Mesh and levels | Solves | Columns |
|---|---|---|---|
| `element_table` | unit square, \(n_x=4,\dots,128\) | exact and GMG (3 GS sweeps), \(\tau=1\) | \(\kappa\), iterations, dimensions |
| `tau_table` | unit square, \(n_x=4,\dots,128\) | GMG (3 GS sweeps), \(\tau=10^{-6},10^{-3},1,10^3,10^6\) | \(\kappa\), iterations per \(\tau\) |
| `disk_exact_table`, `disk_gmg_table` | disk inclusion, 3 refinements | \(\tau_1=1\), \(\tau_2=10^{-6},10^{-3},1,10^3,10^6\) | \(\dim\Sigma_h\), \(\tau_2\), \(\kappa\), PCG iterations |
| `elasticity_exact_table`, `elasticity_gmg_table` | filled cantilever, 1 refinement | \(\mu=1\), \((\lambda_1,\lambda_2)\in\{1,10^3,10^6\}^2\) | MINRES iterations for each element |

The unit square is `meshes/unit-square-4x4.mesh`. The disk study uses
`meshes/disk-inclusion.mesh`, based on MFEM's `data/square-disc.mesh`.
Material 1 is the surrounding square. Material 2 fills the central
24-sided opening of radius 0.2. The stress operator is unconstrained
and the load is Gaussian as above. The four mesh levels have 276, 1,104,
4,416 and 17,664 triangles with the supplied Gmsh mesh. The `disk_figure` target compiles
`meshes/disk-inclusion-diagram.tex`, a standalone TikZ drawing of the
coarsest mesh. The `disk_table` target includes this figure.

To generate a new disk triangulation with the Gmsh Python package, run
the following from the repository root. The script reads `data/square-disc.mesh`
and preserves its 154 exterior triangles and all 24 interface edges.

```sh
python3 addisons_experiments/hx_paper_experiments/meshes/generate_disk.py \
    -o "$run/disk-inclusion.mesh"
```

The script writes the mesh and a matching `disk-inclusion-diagram.tex` in
the output directory. Use `--size` to set the target element size inside
the disk. Omitting `-o` regenerates both files in `meshes/`. Run `make
disk_table` in `tables/` after changing the mesh to refresh the results.

The [mixed elasticity study](cantilever.md#two-materials) uses
`meshes/cantilever_topopt_tri_filled.mesh`, with the original structure
as material 1 and the six filled regions as material 2. Both variants
solve on 77,288 triangles. MINRES uses relative tolerance \(10^{-8}\).
There is no Lanczos step for elasticity.

The exact variants factor both finest-level auxiliary matrices with
UMFPACK. GMG uses one V-cycle per auxiliary space, with rediscretization,
three forward and three backward Gauss--Seidel sweeps per refined level
and UMFPACK on the input mesh.

The optional `cantilever_table` target retains the original unrefined
stress sweep with exact auxiliary solvers on the filled cantilever.

Make caches CSVs and stderr logs under `$(OUT)/runs/<mesh>/`, with separate
`stress/` and `elasticity/` subdirectories for the filled mesh. Make regenerates runs when the
driver, mesh, or Makefile changes. Use a fresh `OUT` when overriding solver
settings on the command line.
Each `$(OUT)/<table>/` contains `results.csv`, `<table>.tex` (a tabular using
booktabs, multirow, graphicx, and siunitx), and `<table>_preview.pdf`.
The paper uses `element_table.tex` as `multigrid_table.tex` and
`cantilever_table.tex` as `topopt_table.tex`. The name `tau_table.tex` is the
same in both places.

### Weighted disk transfer

With a material override, the Argyris transfer averages Hessian rows at new
interface vertices using the local compliance weights. HCT is unchanged.
The disk GMG table in results/disk was generated with the supplied 276-cell
mesh and the disk_gmg_table Make target settings above. Its condition
estimates use 700 steps and were checked against 900 steps. The standalone
TeX includes the tabular and its LaTeX preamble.
