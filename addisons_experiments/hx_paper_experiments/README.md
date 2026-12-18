# HX paper experiments

## Reproduce the four tables

Use an in-tree MFEM Make build of this branch with SuiteSparse enabled.
The drivers link against the configured MFEM library. The formatter uses
only the Python 3 standard library. The meshes are included.

From the repository root, choose an output directory and run

```sh
run=$(mktemp -d /scratch/pazner-codex/hx-paper-XXXXXX)
exp="$PWD/addisons_experiments/hx_paper_experiments"
make -C "$exp" -j4 MFEM_DIR="$PWD" BUILD_DIR="$run/build" OUT="$run/tables"
```

Each target writes a CSV and a LaTeX tabular directly in `OUT`. The four
`.tex` files can be used as the paper's `tables/` directory. The paper
needs booktabs, graphicx, multirow and siunitx.

| Make target | Experiment | Auxiliary solves |
|---|---|---|
| `multigrid_table` | Unit square, 4 to 128 cells per side, $\beta=1$ | Exact and GMG |
| `coeff_table` | Same grids, $\beta=10^{-6},10^{-3},1,10^3,10^6$ | GMG |
| `disc_table` | Fitted disc, $\beta_1=1$, same five values of $\beta_2$ | Four-level GMG |
| `elasticity_table` | Cantilever, $\mu=1$, all nine pairs in $\{1,10^3,10^6\}^2$ | Three-level GMG |

Append one target to the command to run just that study. The default uses
150 distinct solves. The square studies share 18 runs. Each solve has a
CSV and a log under `OUT/runs`. Reuse the same directories to resume a
study. Choose a fresh `OUT` when overriding parameters on the command line.
Without overrides, `BUILD_DIR` and `OUT` default to `build` and `output/tables`
in this directory. Limit parallelism on machines with little memory.
Full Lanczos reorthogonalization stores 700 vectors per large solve.

## Numerical settings

Both drivers use Johnson–Mercier (`jm`), Arnold–Winther (`aw`) and
Hu–Zhang (`hz`). The stress preconditioner adds vertex-star solves
damped by $1/3$, a continuous $P_1$ symmetric tensor correction, and
an Airy correction with HCT for JM and Argyris for AW and HZ.
Each GMG application uses one symmetric V-cycle with rediscretized
operators, three forward and three backward Gauss–Seidel sweeps per
refined level, and UMFPACK on the coarsest grid. Exact solves use
UMFPACK on the finest auxiliary spaces.

- `hx_paper` solves the stress problem with natural boundary conditions.
  The Gaussian load has covariance equal to the assembled operator.
  PCG uses relative tolerance $10^{-8}$. Lanczos estimates the condition
  number in the energy inner product with 700 steps, reduced to 150 on
  the smallest square to avoid loss of orthogonality. Both seeds are 1.
  Three uniform refinements of the 276-triangle disc mesh give 17,664
  triangles. At new interface vertices the Argyris transfer averages the
  coarse Hessians with weights proportional to the material coefficients.
- `cantilever` solves mixed plane-strain elasticity with a clamped left
  boundary, unit downward force on the right and zero traction elsewhere.
  Two refinements of the 5,480-triangle input give 87,680 triangles.
  MINRES uses relative tolerance $10^{-8}$ and a block-diagonal
  preconditioner with constrained HX on stress and the exact elementwise
  displacement mass inverse. The CSV includes the recomputed relative
  residual. The table reports only iterations.

## Manual runs

`make drivers` builds both executables. `make check` also runs small
problems for each element, including a high-contrast disc and comparison
of MINRES with a direct solve. Use `-h` for each driver's options.

```sh
make -C "$exp" BUILD_DIR="$run/build" check
"$run/build/hx_paper" -e jm -r 2 -A 1 -aux exact
"$run/build/hx_paper" -e aw -m "$exp/meshes/disk-inclusion.mesh" -r 3 -bi 1e6
"$run/build/cantilever" -e hz -r 2 -lambda 1 -li 1e6
```

The optional mesh tools use Gmsh for the disc, NumPy and SciPy for
remeshing the cantilever, and Pycairo for its drawing. The cantilever
remesher preserves the boundary and material interface of the supplied
mesh. The disc generator also writes a standalone TikZ diagram.

```sh
python3 "$exp/meshes/generate_disk.py" -o "$run/disk-inclusion.mesh"
python3 "$exp/meshes/remesh_cantilever.py" --size 0.05 -o "$run/beam.mesh"
python3 "$exp/meshes/plot_cantilever.py" -m "$run/beam.mesh" -o "$run/beam.pdf"
```
