// How far hx_paper's rediscretized coarse potential operators are from the
// Galerkin products P^T L_fine P, with and without the point gauge.
#define main hx_paper_main
#include "../hx_paper_experiments/hx_paper.cpp"
#undef main
#include "mg_lanczos.hpp"

int main(int argc, char *argv[])
{
   string mesh_file = HX_DEFAULT_MESH, element = "hct";
   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "Coarse triangle mesh.");
   args.AddOption(&element, "-e", "--element", "hct or argyris.");
   args.ParseCheck(cerr);
   unique_ptr<FiniteElementCollection> fec(FiniteElementCollection::New(
      element == "hct" ? "HCT_2D_P3" : "Argyris_2D_P5"));
   int levels = 3;
   Mesh coarse_mesh(mesh_file.c_str(), 1, 1);
   vector<unique_ptr<Mesh>> meshes;
   meshes.emplace_back(new Mesh(coarse_mesh));
   for (int l = 0; l <= levels; l++)
   {
      meshes.emplace_back(new Mesh(*meshes.back()));
      meshes.back()->UniformRefinement();
   }
   auto build = [](FiniteElementSpace &fes)
   {
      BilinearForm form(&fes);
      form.AddDomainIntegrator(new HessianIntegrator);
      return Assemble(form);
   };
   for (int l = 0; l <= levels; l++)
   {
      FiniteElementSpace coarse(meshes[l].get(), fec.get()),
                         fine(meshes[l+1].get(), fec.get());
      for (bool gauge : {false, true})
      {
         unique_ptr<SparseMatrix> Lc(build(coarse)), Lf(build(fine));
         OperatorHandle T(Operator::MFEM_SPARSEMAT);
         fine.GetTransferOperator(coarse, T);
         SparseMatrix &P = *T.As<SparseMatrix>();
         // Both forms are singular on affine functions; the gauge is needed
         // for the spectral comparison, so it is always imposed there.
         EliminateGauge(*Lc, GaugeDofs(coarse));
         if (gauge)
         {
            EliminateGauge(*Lf, GaugeDofs(fine));
            P.ScaleRows(GaugeMask(P.Height(), GaugeDofs(fine)));
         }
         P.ScaleColumns(GaugeMask(P.Width(), GaugeDofs(coarse)));
         unique_ptr<SparseMatrix> G(RAP(P, *Lf, P));
         for (int d : GaugeDofs(coarse)) { G->Set(d, d, 1.0); }
         const Vector mask = GaugeMask(G->Height(), GaugeDofs(coarse));
         UMFPackSolver Lc_inverse(*Lc);
         // Eigenvalues of Lc^{-1} G: all one for Galerkin coarse operators.
         const mgcond::Spectrum s = mgcond::Lanczos(*G, Lc_inverse, mask, 300,
                                                    1e-8, 5, 1);
         cout << element << ",coarse level " << l << ","
              << (gauge ? "fine gauge rows masked" : "fine gauge rows kept ")
              << ",max-norm diff " << RelativeDifference(*G, *Lc)
              << ",eig(Lc^-1 PtLfP) in [" << s.lo << ", " << s.hi << "]\n";
      }
   }
   return 0;
}
