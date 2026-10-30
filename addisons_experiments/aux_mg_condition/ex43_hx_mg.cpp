// The potential-space multigrid of examples/ex43_hx (-gmg): HXMultigrid with
// the Hessian form, point gauge via constrained prolongations, 1 forward sweep.
#define main ex43_hx_main
#include "../../examples/ex43_hx.cpp"
#undef main
#include "mg_lanczos.hpp"

int main(int argc, char *argv[])
{
   const char *mesh_file = "../data/ref-triangle.mesh";
   std::string element = "hct";
   int refinements = 2;
   bool header = true;
   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "Input triangle mesh.");
   args.AddOption(&refinements, "-r", "--refinements", "Uniform refinements.");
   args.AddOption(&element, "-e", "--element", "hct or argyris.");
   args.AddOption(&header, "-header", "--header", "-no-header", "--no-header", "");
   args.ParseCheck(cerr);
   MFEM_VERIFY(element == "hct" || element == "argyris", "-e is hct or argyris");
   const char *potential_name = element == "hct" ? "HCT_2D_P3" : "Argyris_2D_P5";

   // Hierarchy construction copied from ex43_hx's main with use_gmg = true.
   Mesh mesh(mesh_file);
   H1_FECollection h1_fec(1, 2);
   unique_ptr<FiniteElementCollection> potential_fec(
      FiniteElementCollection::New(potential_name));
   FiniteElementSpaceHierarchy h1_hierarchy(
      &mesh, new FiniteElementSpace(&mesh, &h1_fec, 3, Ordering::byVDIM),
      false, true);
   FiniteElementSpaceHierarchy potential_hierarchy(
      &mesh, new FiniteElementSpace(&mesh, potential_fec.get()), false, true);
   for (int level = 0; level < refinements; level++)
   {
      h1_hierarchy.AddUniformlyRefinedLevel(3, Ordering::byVDIM,
                                            Operator::MFEM_SPARSEMAT);
      Mesh *fine_mesh = h1_hierarchy.GetFinestFESpace().GetMesh();
      FiniteElementSpace *fine_potential =
         new FiniteElementSpace(fine_mesh, potential_fec.get());
      OperatorPtr transfer(Operator::MFEM_SPARSEMAT);
      fine_potential->GetTrueTransferOperator(
         potential_hierarchy.GetFinestFESpace(), transfer);
      potential_hierarchy.AddLevel(fine_mesh, fine_potential, transfer.Ptr(),
                                   false, true, true);
      transfer.SetOperatorOwner(false);
   }

   HXMultigrid mg(potential_hierarchy, nullptr);
   const Operator &L = *mg.GetOperatorAtLevel(mg.NumLevels() - 1);
   Array<int> gauge;
   GetPotentialGaugeDofs(potential_hierarchy.GetFinestFESpace(), gauge);
   Vector mask(L.Height());
   mask = 1.0;
   for (int d : gauge) { mask(d) = 0.0; }
   mgcond::Report("ex43_hx", element, mesh_file, refinements, 1, "V", L, mg, mask,
                  header);
   return 0;
}
