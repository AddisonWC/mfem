// The multigrid of miniapps/solvers/biharmonic_gmg: BiharmonicMultigrid with
// the Hessian form, clamped boundary, 1 forward sweep, V- or W-cycle.
#define main biharmonic_gmg_main
#include "../../miniapps/solvers/biharmonic_gmg.cpp"
#undef main
#include "mg_lanczos.hpp"

int main(int argc, char *argv[])
{
   const char *mesh_file = "../../data/inline-tri.mesh";
   const char *element = "hct";
   int ref_levels = 2;
   bool w_cycle = false, header = true;
   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "Affine triangular mesh.");
   args.AddOption(&element, "-e", "--element", "hct, rhct, bell, or argyris.");
   args.AddOption(&ref_levels, "-r", "--refine", "Uniform multigrid refinements.");
   args.AddOption(&w_cycle, "-w", "--w-cycle", "-v", "--v-cycle", "W- or V-cycle.");
   args.AddOption(&header, "-header", "--header", "-no-header", "--no-header", "");
   args.ParseCheck(cerr);

   // Setup copied from biharmonic_gmg's main.
   unique_ptr<FiniteElementCollection> fec = MakeCollection(element);
   Mesh *coarse_mesh = new Mesh(Mesh::LoadFromFile(mesh_file));
   FiniteElementSpace *coarse_fes = new FiniteElementSpace(coarse_mesh, fec.get());
   FiniteElementSpaceHierarchy hierarchy(coarse_mesh, coarse_fes, true, true);
   for (int level = 0; level < ref_levels; level++)
   {
      hierarchy.AddUniformlyRefinedLevel(1, Ordering::byVDIM,
                                         Operator::MFEM_SPARSEMAT);
   }
   FiniteElementSpace &fine_fes = hierarchy.GetFinestFESpace();
   Array<int> essential_boundary(fine_fes.GetMesh()->bdr_attributes.Max());
   essential_boundary = 1;
   BiharmonicMultigrid multigrid(hierarchy, essential_boundary);
   multigrid.SetCycleType(w_cycle ? Multigrid::CycleType::WCYCLE :
                          Multigrid::CycleType::VCYCLE, 1, 1);
   const Operator &L = *multigrid.GetOperatorAtLevel(multigrid.NumLevels() - 1);
   Array<int> clamped;
   fine_fes.GetEssentialTrueDofs(essential_boundary, clamped);
   Vector mask(L.Height());
   mask = 1.0;
   for (int d : clamped) { mask(d) = 0.0; }
   mgcond::Report("biharmonic_gmg", element, mesh_file, ref_levels, 1,
                  w_cycle ? "W" : "V", L, multigrid, mask, header);
   return 0;
}
