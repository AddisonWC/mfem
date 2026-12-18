# Three-level cantilever elasticity pilot

The coarse mesh has 5,480 triangles. It preserves the exterior and material
interface edges of the filled cantilever and remeshes its interior. Two
uniform refinements give 21,920 and 87,680 triangles. This is a separate
hierarchy from the two-level elasticity tables.

The six runs in results.csv and iterations.tex use the same fine mesh,
mu = 1 and (lambda_1, lambda_2) = (1, 1000000). Each multigrid auxiliary
solve uses three forward and backward sweeps per refined level and a
direct solve on the coarse mesh. The table requires booktabs.

From the repository root with MFEM configured and built with SuiteSparse,
set run to an absolute output directory and run

~~~sh
exp="$PWD/addisons_experiments/hx_paper_experiments"
pilot="$exp/results/cantilever-three-level"
mkdir -p "$run"
make -C "$exp" MFEM_DIR="$PWD" BUILD_DIR="$run/build" "$run/build/cantilever"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for e in aw hz jm; do
  for aux in exact gmg; do
    "$run/build/cantilever" -m "$pilot/cantilever-coarse.mesh" \
      -r 2 -e "$e" -lambda 1 -li 1000000 -mu 1 -tol 1e-8 \
      -maxit 5000 -aux "$aux" -gs 3 > "$run/$e-$aux.csv" || exit 1
  done
done
head -n 1 "$run/aw-exact.csv" > "$run/results.csv"
for e in aw hz jm; do
  for aux in exact gmg; do
    tail -n +2 "$run/$e-$aux.csv" >> "$run/results.csv"
  done
done
~~~

The included mesh is the one used for the reported results. To regenerate
it with NumPy 2 and SciPy, then draw the mesh with Pycairo, run

~~~sh
python3 "$pilot/remesh.py" "$exp/meshes/cantilever_topopt_tri_filled.mesh" \
    "$run/cantilever-coarse.mesh" 0.05
(cd "$run" && python3 "$pilot/plot.py")
~~~
