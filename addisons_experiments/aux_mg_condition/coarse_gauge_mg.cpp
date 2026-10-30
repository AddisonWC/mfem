// Diagnostic variant of hx_paper's potential multigrid (not a configuration
// used anywhere): the affine kernel is left in every fine level and the point
// gauge is imposed only for the coarse direct solve. Prolongations are not
// masked. J^T x is orthogonal to affine potentials, and the transfer
// reproduces affine functions, so the V-cycle only ever sees compatible data.
#define main hx_paper_main
#include "../hx_paper_experiments/hx_paper.cpp"
#undef main
#include "mg_lanczos.hpp"

/// Direct solve of the compatible singular coarse problem: drop the gauge
/// equations (zero their right-hand side) and solve the gauged matrix.
class GaugedCoarseSolve : public Solver
{
   UMFPackSolver inverse;
   Array<int> gauge;
   mutable Vector rhs;
public:
   GaugedCoarseSolve(SparseMatrix &gauged, const Array<int> &g)
      : Solver(gauged.Height()), inverse(gauged), gauge(g) { }
   void Mult(const Vector &x, Vector &y) const override
   {
      rhs = x;
      for (int d : gauge) { rhs(d) = 0.0; }
      inverse.Mult(rhs, y);
   }
   void SetOperator(const Operator &) override { MFEM_ABORT("fixed"); }
};

int main(int argc, char *argv[])
{
   string mesh_file = HX_DEFAULT_MESH, element = "hct";
   int refinements = 2, sweeps = 3;
   bool header = true;
   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "Coarse triangle mesh.");
   args.AddOption(&refinements, "-r", "--refinements", "Uniform refinements.");
   args.AddOption(&element, "-e", "--element", "hct or argyris.");
   args.AddOption(&sweeps, "-gs", "--gs-sweeps", "GS sweeps per smoothing step.");
   args.AddOption(&header, "-header", "--header", "-no-header", "--no-header", "");
   args.ParseCheck(cerr);
   unique_ptr<FiniteElementCollection> fec(FiniteElementCollection::New(
      element == "hct" ? "HCT_2D_P3" : "Argyris_2D_P5"));
   vector<unique_ptr<Mesh>> meshes;
   meshes.emplace_back(new Mesh(mesh_file.c_str(), 1, 1));
   for (int l = 0; l < refinements; l++)
   {
      meshes.emplace_back(new Mesh(*meshes.back()));
      meshes.back()->UniformRefinement();
   }
   vector<unique_ptr<FiniteElementSpace>> spaces;
   vector<unique_ptr<SparseMatrix>> ops, P;
   vector<unique_ptr<Solver>> smoothers;
   unique_ptr<SparseMatrix> coarse_gauged;
   for (size_t l = 0; l < meshes.size(); l++)
   {
      spaces.emplace_back(new FiniteElementSpace(meshes[l].get(), fec.get()));
      BilinearForm form(spaces.back().get());
      form.AddDomainIntegrator(new HessianIntegrator);
      ops.push_back(Assemble(form));
      if (l == 0)
      {
         // Multigrid applies the coarsest "smoother" directly to P^T r.
         coarse_gauged.reset(new SparseMatrix(*ops.back()));
         EliminateGauge(*coarse_gauged, GaugeDofs(*spaces.back()));
         smoothers.emplace_back(new GaugedCoarseSolve(*coarse_gauged,
                                                       GaugeDofs(*spaces.back())));
      }
      else
      {
         OperatorHandle T(Operator::MFEM_SPARSEMAT);
         spaces.back()->GetTransferOperator(*spaces[l-1], T);
         T.SetOperatorOwner(false);
         P.emplace_back(T.As<SparseMatrix>());
         smoothers.emplace_back(new GSSmoother(*ops.back(), 1, sweeps));
      }
   }
   Array<Operator *> level_ops, level_P;
   Array<Solver *> level_smoothers;
   Array<bool> own_ops, own_smoothers, own_P;
   for (size_t l = 0; l < meshes.size(); l++)
   {
      level_ops.Append(ops[l].get()); level_smoothers.Append(smoothers[l].get());
      own_ops.Append(false); own_smoothers.Append(false);
   }
   for (auto &p : P) { level_P.Append(p.get()); own_P.Append(false); }
   Multigrid mg(level_ops, level_smoothers, level_P, own_ops, own_smoothers, own_P);
   const SparseMatrix &L = *ops.back();
   Vector mask(L.Height());
   mask = 1.0;
   // Kernel vectors k_j: affine, one at gauge DOF j and zero at the others.
   const Array<int> gauge = GaugeDofs(*spaces.back());
   SparseMatrix fine_gauged(L);
   EliminateGauge(fine_gauged, gauge);
   UMFPackSolver fine_inverse(fine_gauged);
   vector<Vector> kernel;
   for (int j = 0; j < gauge.Size(); j++)
   {
      Vector e(L.Height()), r(L.Height()), v(L.Height());
      e = 0.0; e(gauge[j]) = 1.0;
      L.Mult(e, r);
      for (int d : gauge) { r(d) = 0.0; }
      fine_inverse.Mult(r, v);
      e -= v;
      kernel.push_back(e);
   }
   Vector check(L.Height());
   for (const Vector &k : kernel)
   {
      L.Mult(k, check);
      MFEM_VERIFY(check.Normlinf() <= 1e-8*L.MaxNorm()*k.Normlinf(),
                  "kernel vector is not in the kernel");
   }
   auto canonical = [&](Vector &v)
   {
      Vector values(gauge.Size());
      for (int j = 0; j < gauge.Size(); j++) { values(j) = v(gauge[j]); }
      for (int j = 0; j < gauge.Size(); j++) { v.Add(-values(j), kernel[j]); }
   };
   mgcond::Report("coarse_gauge_only", element, mesh_file, refinements, sweeps,
                  "V", L, mg, mask, header, true,
                  canonical);
   return 0;
}
