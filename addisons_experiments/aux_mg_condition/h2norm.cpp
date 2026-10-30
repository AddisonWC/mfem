// hx_paper's potential space with the full H^2 norm instead of the Airy
// seminorm: L = (A airy phi, airy psi) + c [(phi, psi) + (grad phi, grad psi)].
// L is nonsingular, so no gauge is imposed on any level.
//
//   -mode mg:     kappa of one V-cycle on L (hx_paper's AuxiliaryInverse).
//   -mode hx:     kappa of hx_paper's additive HX with L_Q replaced by L
//                 (-form h2) or the original gauged Airy form (-form airy).
//   -mode time:   fine-level assembly times of the two potential forms.
//   -mode check:  the H^2 integrator against stock integrators.
#define main hx_paper_main
#include "../hx_paper_experiments/hx_paper.cpp"
#undef main
#include "mg_lanczos.hpp"
#include <chrono>

namespace
{

/// (A airy phi, airy psi) + c [(phi, psi) + (grad phi, grad psi)], with
/// physical shapes and the Alfeld split for macro elements.
class H2NormIntegrator : public BilinearFormIntegrator
{
   const DenseMatrix &A;
   const real_t c;
   const bool cheap;
public:
   /// With @a cheap_rule, use the Airy form's quadrature (order 2k-4) for all
   /// terms: exact on the affine kernel, under-integrated otherwise.
   H2NormIntegrator(const DenseMatrix &a, real_t lower, bool cheap_rule = false)
      : A(a), c(lower), cheap(cheap_rule) { }
   void AssembleElementMatrix(const FiniteElement &el, ElementTransformation &T,
                              DenseMatrix &elmat) override
   {
      const int dof = el.GetDof();
      DenseMatrix hessian(dof, 3), V(3, dof), AV(3, dof), dshape(dof, 2);
      Vector shape(dof);
      elmat.SetSize(dof);
      elmat = 0.0;
      const IntegrationRule &base = IntRules.Get(el.GetGeomType(),
                                                 2*el.GetOrder() - (cheap ? 4 : 0) +
                                                 T.OrderW());
      unique_ptr<IntegrationRule> split;
      const IntegrationRule *ir = &base;
      if (el.GetIntegrationPartition() == FiniteElement::IntegrationPartition::ALFELD)
      {
         split.reset(base.ApplyToTriangleAlfeldSplit());
         ir = split.get();
      }
      for (int q = 0; q < ir->GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir->IntPoint(q);
         T.SetIntPoint(&ip);
         const real_t w = ip.weight*T.Weight();
         el.CalcPhysHessian(T, hessian); // columns (xx, xy, yy)
         for (int i = 0; i < dof; i++)
         {
            V(0,i) = hessian(i,2); V(1,i) = hessian(i,0);
            V(2,i) = -M_SQRT2*hessian(i,1);
         }
         Mult(A, V, AV);
         AddMult_a_AtB(w, V, AV, elmat);
         if (c != 0.0)
         {
            el.CalcPhysShape(T, shape);
            el.CalcPhysDShape(T, dshape);
            AddMult_a_VVt(c*w, shape, elmat);
            AddMult_a_AAt(c*w, dshape, elmat);
         }
      }
   }
};

double Seconds(std::chrono::steady_clock::time_point start)
{ return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(); }

} // namespace

int main(int argc, char *argv[])
{
   string mesh_file = HX_DEFAULT_MESH, element = "hct", compliance = "1",
          mode = "mg", form_name = "h2", aux = "gmg";
   int refinements = 2, sweeps = 3, degree = 1;
   real_t lower = 1.0, damping = 1.0/3.0;
   bool header = true, cheap = false;
   OptionsParser args(argc, argv);
   args.AddOption(&mode, "-mode", "--mode", "mg, hx, time, or check.");
   args.AddOption(&mesh_file, "-m", "--mesh", "Coarse triangle mesh.");
   args.AddOption(&refinements, "-r", "--refinements", "Uniform refinements.");
   args.AddOption(&element, "-e", "--element",
                  "mg/time/check: hct or argyris. hx: jm, aw, or hz.");
   args.AddOption(&form_name, "-form", "--form", "hx: h2 or airy (original).");
   args.AddOption(&aux, "-aux", "--auxiliary", "hx: exact or gmg.");
   args.AddOption(&lower, "-c", "--lower", "Weight of the L2 and H1 terms.");
   args.AddOption(&compliance, "-A", "--compliance", "As in hx_paper.");
   args.AddOption(&sweeps, "-gs", "--gs-sweeps", "GS sweeps per smoothing step.");
   args.AddOption(&degree, "-k", "--h1-degree", "hx: Lagrange degree of S_h.");
   args.AddOption(&damping, "-w", "--damping", "hx: vertex-star damping.");
   args.AddOption(&cheap, "-cheap", "--cheap-quadrature", "-full", "--full-quadrature",
                  "Integrate the L2/H1 terms with the Airy form's quadrature.");
   args.AddOption(&header, "-header", "--header", "-no-header", "--no-header", "");
   args.ParseCheck(cerr);
   const DenseMatrix A_compliance = ParseCompliance(compliance);

   vector<unique_ptr<Mesh>> meshes;
   meshes.emplace_back(new Mesh(mesh_file.c_str(), 1, 1));
   CheckMesh(*meshes[0]);
   for (int l = 0; l < refinements; l++)
   {
      meshes.emplace_back(new Mesh(*meshes.back()));
      meshes.back()->UniformRefinement();
   }
   auto h2_form = [&](FiniteElementSpace &fes)
   {
      BilinearForm form(&fes);
      form.AddDomainIntegrator(new H2NormIntegrator(A_compliance, lower, cheap));
      return Assemble(form);
   };
   auto airy_form = [&](FiniteElementSpace &fes)
   {
      BilinearForm form(&fes);
      form.AddDomainIntegrator(new ComplianceAiryIntegrator(A_compliance));
      return Assemble(form);
   };

   if (mode == "mg" || mode == "time" || mode == "check")
   {
      MFEM_VERIFY(element == "hct" || element == "argyris", "-e is hct or argyris");
      unique_ptr<FiniteElementCollection> fec(FiniteElementCollection::New(
         element == "hct" ? "HCT_2D_P3" : "Argyris_2D_P5"));
      if (mode == "mg")
      {
         AuxiliaryInverse potential(meshes, *fec, 1, true, sweeps, h2_form, false);
         const SparseMatrix &L = potential.FinestOperator();
         Vector mask(L.Height());
         mask = 1.0;
         mgcond::Report(string(cheap ? "h2cheap" : "h2norm") + "_c" + to_string(lower), element, mesh_file,
                        refinements, sweeps, "V", L,
                        const_cast<Solver &>(potential.Inverse()), mask, header);
         return 0;
      }
      FiniteElementSpace fes(meshes.back().get(), fec.get());
      if (mode == "time")
      {
         // Best of three, fine level only.
         double t_airy = 1e30, t_h2 = 1e30;
         for (int rep = 0; rep < 3; rep++)
         {
            auto start = std::chrono::steady_clock::now();
            airy_form(fes);
            t_airy = std::min(t_airy, Seconds(start));
            start = std::chrono::steady_clock::now();
            h2_form(fes);
            t_h2 = std::min(t_h2, Seconds(start));
         }
         if (header) { cout << "element,refinements,n,airy_s,h2_s,ratio\n"; }
         cout << element << ',' << refinements << ',' << fes.GetVSize() << ','
              << t_airy << ',' << t_h2 << ',' << t_h2/t_airy << endl;
         return 0;
      }
      // check: Airy part against ComplianceAiryIntegrator; lower-order part
      // against stock Mass/Diffusion, with and without an explicit Alfeld rule.
      unique_ptr<SparseMatrix> H2(h2_form(fes)), Airy(airy_form(fes));
      unique_ptr<SparseMatrix> lower_mine(Add(1.0, *H2, -1.0, *Airy));
      const FiniteElement &fe = *fes.GetFE(0);
      const IntegrationRule &base = IntRules.Get(fe.GetGeomType(), 2*fe.GetOrder());
      unique_ptr<IntegrationRule> split(
         fe.GetIntegrationPartition() == FiniteElement::IntegrationPartition::ALFELD ?
         base.ApplyToTriangleAlfeldSplit() : new IntegrationRule(base));
      ConstantCoefficient c_coeff(lower);
      for (bool explicit_rule : {false, true})
      {
         BilinearForm stock(&fes);
         auto mass = new MassIntegrator(c_coeff);
         auto diffusion = new DiffusionIntegrator(c_coeff);
         if (explicit_rule) { mass->SetIntRule(split.get()); diffusion->SetIntRule(split.get()); }
         stock.AddDomainIntegrator(mass);
         stock.AddDomainIntegrator(diffusion);
         unique_ptr<SparseMatrix> S(Assemble(stock));
         cout << element << ": stock Mass+Diffusion "
              << (explicit_rule ? "with Alfeld rule   " : "with default rules ")
              << "vs H2NormIntegrator lower-order part: rel. max diff "
              << RelativeDifference(*S, *lower_mine) << '\n';
      }
      // Exact energies of affine functions phi = 1, x - x0, y - y0 (x0 =
      // vertex 0), recovered as kernel vectors of the gauged Hessian form.
      unique_ptr<SparseMatrix> Hs(airy_form(fes));
      const Array<int> g = GaugeDofs(fes);
      SparseMatrix Hg(*Hs);
      EliminateGauge(Hg, g);
      UMFPackSolver Hinv(Hg);
      const real_t *x0 = meshes.back()->GetVertex(0);
      // Integrals over the domain of 1, (x-x0)^2, (y-y0)^2 by a P2-exact rule.
      real_t m[3] = {0, 0, 0};
      for (int e = 0; e < meshes.back()->GetNE(); e++)
      {
         ElementTransformation &T = *meshes.back()->GetElementTransformation(e);
         const IntegrationRule &ir = IntRules.Get(Geometry::TRIANGLE, 2);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            T.SetIntPoint(&ir.IntPoint(q));
            Vector X; T.Transform(ir.IntPoint(q), X);
            const real_t w = ir.IntPoint(q).weight*T.Weight();
            m[0] += w; m[1] += w*(X(0)-x0[0])*(X(0)-x0[0]);
            m[2] += w*(X(1)-x0[1])*(X(1)-x0[1]);
         }
      }
      BilinearForm stock(&fes);
      ConstantCoefficient one(1.0);
      auto mass = new MassIntegrator(one);
      auto diffusion = new DiffusionIntegrator(one);
      mass->SetIntRule(split.get()); diffusion->SetIntRule(split.get());
      stock.AddDomainIntegrator(mass); stock.AddDomainIntegrator(diffusion);
      unique_ptr<SparseMatrix> S(Assemble(stock));
      const char *names[3] = {"1", "x-x0", "y-y0"};
      for (int j = 0; j < 3; j++)
      {
         Vector k(fes.GetVSize()), r(k.Size()), v(k.Size()), Lk(k.Size());
         k = 0.0; k(g[j]) = 1.0;
         Hs->Mult(k, r);
         for (int d : g) { r(d) = 0.0; }
         Hinv.Mult(r, v);
         k -= v;
         const real_t exact = m[j] + (j ? m[0] : 0.0);
         lower_mine->Mult(k, Lk);
         const real_t mine = (k*Lk)/lower;
         S->Mult(k, Lk);
         cout << element << ": phi = " << names[j] << ", exact |phi|_H1^2 = " << exact
              << ", H2NormIntegrator " << mine << ", stock " << (k*Lk) << '\n';
      }
      return 0;
   }

   // hx mode: hx_paper's main with the potential form swapped.
   MFEM_VERIFY(mode == "hx", "unknown mode");
   string stress_name, potential_name;
   if (element == "jm") { stress_name = "JM_2D_P1_SplitVertex"; potential_name = "HCT_2D_P3"; }
   else if (element == "hz") { stress_name = "HZ_2D_P3"; potential_name = "Argyris_2D_P5"; }
   else if (element == "aw") { stress_name = "AW_2D_P3"; potential_name = "Argyris_2D_P5"; }
   else { MFEM_ABORT("unknown element " << element); }
   const bool gauge = form_name == "airy";
   MFEM_VERIFY(gauge || form_name == "h2", "-form is h2 or airy");
   Mesh &mesh = *meshes.back();
   unique_ptr<FiniteElementCollection> stress_fec(
      FiniteElementCollection::New(stress_name.c_str()));
   unique_ptr<FiniteElementCollection> potential_fec(
      FiniteElementCollection::New(potential_name.c_str()));
   H1_FECollection h1_fec(degree, 2);
   FiniteElementSpace stress(&mesh, stress_fec.get());
   BilinearForm system_form(&stress), unweighted_form(&stress);
   system_form.AddDomainIntegrator(new ComplianceMassIntegrator(A_compliance));
   system_form.AddDomainIntegrator(new MatrixDivDivIntegrator);
   unweighted_form.AddDomainIntegrator(new MatrixFEMassIntegrator);
   unweighted_form.AddDomainIntegrator(new MatrixDivDivIntegrator);
   unique_ptr<SparseMatrix> A(Assemble(system_form)), A0(Assemble(unweighted_form));
   DenseMatrix frobenius(3);
   frobenius = 0.0;
   frobenius(0,0) = frobenius(2,2) = 1.0; frobenius(1,1) = 2.0;
   MatrixConstantCoefficient h1_weight(frobenius);
   const bool multigrid = aux == "gmg";
   AuxiliaryInverse h1(meshes, h1_fec, 3, multigrid, sweeps,
                       [&](FiniteElementSpace &fes)
   {
      BilinearForm form(&fes);
      form.AddDomainIntegrator(new VectorMassIntegrator(h1_weight));
      form.AddDomainIntegrator(new VectorDiffusionIntegrator(h1_weight));
      return Assemble(form);
   }, false);
   AuxiliaryInverse potential(meshes, *potential_fec, 1, multigrid, sweeps,
                              gauge ? AuxiliaryInverse::FormBuilder(airy_form) :
                              AuxiliaryInverse::FormBuilder(h2_form), gauge);
   unique_ptr<SparseMatrix> Pi(Interpolation(h1.Finest(), stress,
                                             new IdentityInterpolator));
   unique_ptr<SparseMatrix> J(Interpolation(potential.Finest(), stress,
                                            new AiryInterpolator));
   const Array<int> gauge_dofs = gauge ? GaugeDofs(potential.Finest()) : Array<int>();
   StarSmoother R(*A0, stress);
   AdditiveHX B(R, damping, *Pi, h1.Inverse(), *J, potential.Inverse(), gauge_dofs);
   Vector mask(A->Height());
   mask = 1.0;
   mgcond::Report("hx_" + form_name + (cheap ? "cheap_" : "_") + aux, element, mesh_file, refinements,
                  multigrid ? sweeps : 0, "V", *A, B, mask, header);
   return 0;
}
