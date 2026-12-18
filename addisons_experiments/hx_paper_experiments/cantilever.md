# Mixed elasticity on the cantilever

From `addisons_experiments/hx_paper_experiments` with the in-tree MFEM
Makefile build and SuiteSparse enabled, run

```sh
make -j4 build/cantilever
./build/cantilever -e jm -lambda 1 -mu 1 -o output/jm
```

Open `output/jm/cantilever/cantilever.pvd` in ParaView. The collection
contains displacement and the three in-plane stress components. JM output
uses the Alfeld triangles to preserve jumps within each mesh triangle.
Omit `-o` to skip visualization. The default print level leaves stdout
for CSV and sends setup information to stderr.

For a quick test with an independent sparse direct solve, use the small
one-hole mesh. The CMake project also registers this check for each stress
element at both Lamé parameter ratios 1 and a million.

```sh
./build/cantilever -m meshes/cantilever-test.mesh -e aw -lambda 1e6 -tol 1e-10 -check
```

Use the following loop to study the nearly incompressible limit on the
full mesh. Replace `jm` with `aw` or `hz` to change the stress element.
The default mesh has 11,002 triangles before any uniform refinements
(`-r`, default 0). Auxiliary solves and dense patch inverses can
make refined runs expensive.

```sh
mkdir -p output
for lam in 1 100 10000 1000000; do
  ./build/cantilever -e jm -lambda "$lam" -mu 1 > "output/jm-$lam.csv" || break
done
```

## Two materials

On `meshes/cantilever_topopt_tri_filled.mesh`, element attribute 1 marks
the 11,002 original triangles and attribute 2 marks the 8,320 triangles
inside the six former holes. The exterior and applied load are unchanged.
Use `-lambda` for the structure and `-li` (`--lambda-inclusions`) for the
inclusions. Omitting `-li` applies `-lambda` everywhere. Both regions use
the same shear modulus `-mu`.

```sh
mesh=meshes/cantilever_topopt_tri_filled.mesh
./build/cantilever -m "$mesh" -lambda 1e6 -li 1 -mu 1
./build/cantilever -m "$mesh" -lambda 1 -li 1e6 -mu 1
```

The stress mass and Airy terms use the local compliance. Its trace divided
by three weights the $H^1$ mass and the lower-order $H^2$ terms on each
element. The displacement mass inverse is unchanged. The CSV columns
`lambda` and `lambda_inclusions` report both values.

### Reproducing the paired elasticity tables

With the in-tree MFEM Make build and `pdflatex` available, set `run` to
an absolute output directory. From the repository root run

```sh
make -C addisons_experiments/hx_paper_experiments/tables -j4 \
     MFEM_DIR="$PWD" BUILD_DIR="${run:?}/build" OUT="$run/tables" \
     elasticity_table
```

This runs `elasticity_exact_table` and `elasticity_gmg_table` on the same
uniformly refined filled mesh (77,288 triangles). Each table compares
MINRES iterations for all nine ordered pairs
$\lambda_1,\lambda_2\in\{1,10^3,10^6\}$ starting with $(1,1)$. Both
materials have $\mu=1$. The CSV also records compliance work, residuals,
reactions, traction errors, the auxiliary solver and the GMG sweep count.

## Problem

We use the plane-strain Hellinger–Reissner formulation with zero body force.
The Lamé parameters default to $\lambda=\mu=1$ and must satisfy
$\mu>0$ and $\lambda+\mu>0$. The compliance is

$$
\mathcal A\sigma=\frac{1}{2\mu}\left(\sigma-
\frac{\lambda}{2(\lambda+\mu)}\operatorname{tr}(\sigma)I\right).
$$

On the original perforated beam, the two vertical segments at $x=0$ have
zero displacement. The entire
vertical segment at $x=3$ carries a uniform downward traction of resultant
$(0,-1)$. This spans all eight edges in the diagram, including the two
outside mesh attribute 2. The remaining boundary and all six holes are
traction-free. For other meshes the driver uses vertical edges at the
minimum and maximum horizontal coordinates.

The displacement condition enters naturally. We impose traction by writing
$\sigma=\ell+Ps$, with $\ell$ a stress lifting and $P$ an orthonormal basis
for stress coefficients with zero traction on the prescribed-traction
boundary. JM represents the uniform traction exactly. AW and HZ share a
symmetric stress tensor at each vertex. At the two load corners, a jump to
zero traction on the adjacent edge is generally incompatible with that
tensor. We set the corner stress to zero and match the constant and linear
traction moments on each loaded edge, preserving total force and moment.

| Stress | Discontinuous vector displacement | Airy potential |
|---|---|---|
| Johnson–Mercier (`jm`) | Constants on each Alfeld subtriangle | HCT |
| Arnold–Winther (`aw`) | Linear on each triangle | Argyris |
| Hu–Zhang (`hz`) | Quadratic on each triangle | Argyris |

## Solver and diagnostics

Let $M$ be the compliance mass matrix, $G$ the weak divergence matrix,
$M_u$ the displacement mass matrix and $D=GP$. We solve

$$
\begin{pmatrix}P^TMP&D^T\\ D&0\end{pmatrix}
\begin{pmatrix}s\\u\end{pmatrix}
=-\begin{pmatrix}P^TM\ell\\G\ell\end{pmatrix}.
$$

MINRES uses the block diagonal preconditioner
$\operatorname{diag}(B_{\rm HX},M_u^{-1})$. The second block is inverted
exactly on each element. The stress block approximates the inverse of
$P^TMP+D^TM_u^{-1}D$ with vertex-star solves of weight $1/3$ and
two auxiliary solves for continuous linear symmetric tensors and the Airy
potential. The [auxiliary norms](README.md) use the material compliance.
The auxiliary maps respect homogeneous traction. Each connected traction
component has independent affine boundary data for the potential, with
the full $H^2$ form controlling the affine kernel.

Use `-aux exact` (default) for UMFPACK on the finest auxiliary matrices
or `-aux gmg -gs 3` for a symmetric V-cycle with three forward and three
backward Gauss--Seidel sweeps on each refined level and UMFPACK on the
coarsest level. Each uniform refinement adds a level. The table uses
`-r 1`, so the coarse mesh has 19,322 triangles. The displacement mass
inverse stays exact in both cases.

Each auxiliary operator is rediscretized with its boundary constraints.
To prolong, expand the coarse coefficients, apply the finite-element
transfer and recover the independent fine coefficients. For the Airy
trace $a+bx+cy$, recover $(b,c)$ from the gradient and $a$ from the value
at one vertex per connected traction component. The residual transfer is
the transpose. With `-check`, the driver verifies that prolongation followed
by expansion agrees with transferring the expanded coarse field.

The CSV reports total and free stress dimensions, displacement dimension,
MINRES iterations, estimated and recomputed relative residuals in the
preconditioner norm, applied vertical force, support force and moment
about the origin, largest prescribed edge moment error, and compliance
work $\sigma^TM\sigma$. On the full beam, the expected reaction is
$(0,1)$ with moment 3. The default tolerance is $10^{-8}$ (`-tol`) and
the iteration limit is 5000 (`-maxit`). The driver returns a failure status
on nonconvergence, an excessive recomputed residual or a failed load check.
Use `-check` on small meshes to verify the div-div form, constrained Airy
image, balance and agreement with a monolithic UMFPACK solve.

The [three-level cantilever pilot](results/cantilever-three-level/README.md) uses a remeshed coarse grid and two uniform refinements.
