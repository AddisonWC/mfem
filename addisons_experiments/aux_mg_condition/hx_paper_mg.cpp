// The potential-space multigrid of hx_paper (-aux gmg): AuxiliaryInverse with
// the A-weighted Airy form, point gauge on every level, -gs forward sweeps.
#define main hx_paper_main
#include "../hx_paper_experiments/hx_paper.cpp"
#undef main
#include "mg_lanczos.hpp"

int main(int argc, char *argv[])
{
   string mesh_file = HX_DEFAULT_MESH, element = "hct", compliance = "1";
   int refinements = 2, sweeps = 3;
   bool header = true;
   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "Coarse triangle mesh.");
   args.AddOption(&refinements, "-r", "--refinements", "Uniform refinements.");
   args.AddOption(&element, "-e", "--element", "hct or argyris.");
   args.AddOption(&compliance, "-A", "--compliance", "As in hx_paper.");
   args.AddOption(&sweeps, "-gs", "--gs-sweeps", "GS sweeps per smoothing step.");
   args.AddOption(&header, "-header", "--header", "-no-header", "--no-header", "");
   args.ParseCheck(cerr);
   const string fec_name = element == "hct" ? "HCT_2D_P3" : "Argyris_2D_P5";
   MFEM_VERIFY(element == "hct" || element == "argyris", "-e is hct or argyris");
   const DenseMatrix A_compliance = ParseCompliance(compliance);

   // Mesh hierarchy exactly as in hx_paper's main.
   vector<unique_ptr<Mesh>> meshes;
   meshes.emplace_back(new Mesh(mesh_file.c_str(), 1, 1));
   CheckMesh(*meshes[0]);
   for (int l = 0; l < refinements; l++)
   {
      meshes.emplace_back(new Mesh(*meshes.back()));
      meshes.back()->UniformRefinement();
   }
   unique_ptr<FiniteElementCollection> fec(FiniteElementCollection::New(fec_name.c_str()));
   AuxiliaryInverse potential(meshes, *fec, 1, true, sweeps,
                              [&](FiniteElementSpace &fes)
   {
      BilinearForm form(&fes);
      form.AddDomainIntegrator(new ComplianceAiryIntegrator(A_compliance));
      return Assemble(form);
   }, true);
   const SparseMatrix &L = potential.FinestOperator();
   const Vector mask = GaugeMask(L.Height(), GaugeDofs(potential.Finest()));
   mgcond::Report("hx_paper", element, mesh_file, refinements, sweeps, "V",
                  L, const_cast<Solver &>(potential.Inverse()), mask, header);
   return 0;
}
