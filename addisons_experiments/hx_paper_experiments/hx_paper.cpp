// Additive HX preconditioner for (A sigma, tau) + (div sigma, div tau) on the
// lowest-order JM, Hu--Zhang, and Arnold--Winther stress spaces, with no
// boundary conditions. One run reports space dimensions, PCG iterations for a
// random load, and Lanczos estimates of the spectrum of B A. See README.md.
//
//   B = w R + Pi L_S^{-1} Pi^T + J L_Q^{-1} J^T
//
// R:   Jacobi or vertex-star patches of the assembled system matrix.
// Pi:  canonical stress interpolant of continuous P_k symmetric tensors S_h.
// L_S: H1 form on S_h, c (z, z) + (grad z, grad z), c = tr(A)/3.
// J:   Airy map from the potential space Q_h (HCT for JM, Argyris otherwise).
// L_Q: the full H^2 norm (A airy phi, airy psi) + c [(phi, psi) +
//      (grad phi, grad psi)] with c = tr(A)/3, so L_Q = tau ||.||_{H^2}^2 for
//      A = tau I. It is nonsingular, so no gauge is needed.
// L_S^{-1}, L_Q^{-1}: UMFPACK on the finest mesh, or one V-cycle with
//      rediscretized level operators, n forward Gauss--Seidel sweeps going
//      down, n backward sweeps going up, and UMFPACK on the input mesh.
#include "hx_common.hpp"
#include <limits>
#include <random>
#include <sstream>

using namespace mfem;
using namespace std;
using namespace hx;

namespace
{
DenseMatrix ParseCompliance(const string &spec)
{
   istringstream in(spec);
   vector<real_t> c;
   real_t value;
   while (in >> value) { c.push_back(value); }
   MFEM_VERIFY(in.eof() && (c.size() == 1 || c.size() == 9),
               "-A takes 1 number (tau I) or 9 numbers (row-major Mandel matrix)");
   DenseMatrix A(3);
   A = 0.0;
   if (c.size() == 1) { A(0,0) = A(1,1) = A(2,2) = c[0]; }
   else for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { A(i,j) = c[3*i+j]; }
   for (int i = 0; i < 3; i++)
      for (int j = 0; j < i; j++)
         MFEM_VERIFY(std::abs(A(i,j) - A(j,i)) <= 1e-14*A.MaxMaxNorm(),
                     "the compliance matrix must be symmetric");
   // Cholesky, to reject matrices that are not positive definite.
   DenseMatrix L(A);
   for (int j = 0; j < 3; j++)
   {
      for (int k = 0; k < j; k++) { L(j,j) -= L(j,k)*L(j,k); }
      MFEM_VERIFY(L(j,j) > 0, "the compliance matrix must be positive definite");
      L(j,j) = sqrt(L(j,j));
      for (int i = j+1; i < 3; i++)
      {
         for (int k = 0; k < j; k++) { L(i,j) -= L(i,k)*L(j,k); }
         L(i,j) /= L(j,j);
      }
   }
   return A;
}

// ComputeElementMatrix (used for the Gaussian load) does not apply domain
// markers. Select the material inside the integrator for both assembly paths.
template <typename LocalIntegrator>
class MaterialIntegrator : public BilinearFormIntegrator
{
   LocalIntegrator structure, inclusions;
public:
   MaterialIntegrator(const DenseMatrix &A, const DenseMatrix &Ai)
      : structure(A), inclusions(Ai) { }
   void AssembleElementMatrix(const FiniteElement &el, ElementTransformation &T,
                              DenseMatrix &matrix) override
   {
      auto &integrator = T.Attribute == 2 ? inclusions : structure;
      integrator.AssembleElementMatrix(el, T, matrix);
   }
};

/** Assemble the stress matrix and, for PCG, a Gaussian load with covariance
    equal to that matrix. Independent element loads L_e g_e have covariance
    L_e L_e^T = A_e, so their covariances add under the same signed assembly. */
unique_ptr<SparseMatrix> AssembleSystem(const BilinearForm &form, Vector *rhs,
                                        int seed)
{
   const FiniteElementSpace &fes = *form.FESpace();
   unique_ptr<SparseMatrix> A(new SparseMatrix(fes.GetVSize()));
   std::mt19937 gen(seed);
   std::normal_distribution<double> normal;
   if (rhs)
   {
      rhs->SetSize(fes.GetVSize());
      *rhs = 0.0;
   }

   Array<int> vdofs;
   DofTransformation doftrans;
   DenseMatrix Ae;
   Vector be;
   for (int e = 0; e < fes.GetNE(); e++)
   {
      fes.GetElementVDofs(e, vdofs, doftrans);
      form.ComputeElementMatrix(e, Ae);
      doftrans.TransformDual(Ae);
      A->AddSubMatrix(vdofs, vdofs, Ae);
      if (!rhs) { continue; }

      // Factor in place only after assembling the original element matrix.
      const int n = Ae.Height();
      CholeskyFactors chol(Ae.Data());
      MFEM_VERIFY(chol.Factor(n), "Cholesky failed on stress element " << e);
      be.SetSize(n);
      for (int i = 0; i < n; i++) { be(i) = normal(gen); }
      chol.LMult(n, 1, be.GetData());
      rhs->AddElementVector(vdofs, be);
   }
   A->Finalize();
   return A;
}

class JacobiSmoother : public Solver
{
   Vector diagonal;
public:
   explicit JacobiSmoother(const SparseMatrix &A) : Solver(A.Height())
   { A.GetDiag(diagonal); }
   void Mult(const Vector &x, Vector &y) const override
   {
      y.SetSize(x.Size());
      for (int i = 0; i < x.Size(); i++) { y(i) = x(i)/diagonal(i); }
   }
   void SetOperator(const Operator &) override { MFEM_ABORT("fixed smoother"); }
};

Vector RandomVector(int n, int seed)
{
   std::mt19937 gen(seed);
   std::normal_distribution<double> normal;
   Vector v(n);
   for (int i = 0; i < n; i++) { v(i) = normal(gen); }
   return v;
}

/// Number of eigenvalues of the symmetric tridiagonal (a, b) below x.
int CountBelow(const vector<double> &a, const vector<double> &b, double x)
{
   int count = 0;
   double d = 1.0;
   for (size_t i = 0; i < a.size(); i++)
   {
      d = a[i] - x - (i ? b[i-1]*b[i-1]/d : 0.0);
      if (d == 0.0) { d = -1e-300; }
      if (d < 0.0) { count++; }
   }
   return count;
}

/// The k-th smallest eigenvalue (k = 1..m) by Sturm bisection.
double TridiagonalEigenvalue(const vector<double> &a, const vector<double> &b,
                             int k)
{
   double lo = a[0], hi = a[0];
   for (size_t i = 0; i < a.size(); i++)
   {
      const double r = (i ? std::abs(b[i-1]) : 0.0) +
                       (i+1 < a.size() ? std::abs(b[i]) : 0.0);
      lo = std::min(lo, a[i] - r); hi = std::max(hi, a[i] + r);
   }
   for (int it = 0; it < 200 &&
        hi - lo > 1e-15*std::max(std::abs(lo), std::abs(hi)); it++)
   {
      const double mid = 0.5*(lo + hi);
      if (CountBelow(a, b, mid) >= k) { hi = mid; }
      else { lo = mid; }
   }
   return 0.5*(lo + hi);
}

struct Spectrum { double lo = 0, hi = 0; int steps = 0; };

/** Ritz extremes of B A in the A inner product, with full (twice repeated)
    reorthogonalization. Stops after max_steps, on breakdown, or when kappa has
    changed by at most tol (relative) over the last @a window steps. Ritz
    values are inner bounds, so kappa is a lower estimate. */
Spectrum Lanczos(const SparseMatrix &A, const Solver &B, int max_steps,
                 double tol, int window, int seed)
{
   const int n = A.Height();
   max_steps = std::min(n, max_steps);
   vector<Vector> Q;
   vector<double> alpha, beta, kappa;
   Vector q = RandomVector(n, seed), aq(n), w(n), aw(n);
   A.Mult(q, aq);
   const double norm = sqrt(q*aq);
   q /= norm; aq /= norm;
   Spectrum s;
   for (int k = 0; k < max_steps; k++)
   {
      Q.push_back(q);
      B.Mult(aq, w);
      alpha.push_back(aq*w);
      for (int pass = 0; pass < 2; pass++)
      {
         A.Mult(w, aw);
         for (const Vector &qj : Q) { w.Add(-(qj*aw), qj); }
      }
      A.Mult(w, aw);
      const double b = sqrt(std::max(0.0, double(w*aw)));
      const int m = k + 1;
      s.lo = TridiagonalEigenvalue(alpha, beta, 1);
      s.hi = TridiagonalEigenvalue(alpha, beta, m);
      s.steps = m;
      kappa.push_back(s.hi/s.lo);
      if (b <= 1e-12*s.hi) { break; } // invariant subspace: Ritz values exact
      if (tol > 0 && m > window &&
          std::abs(kappa[m-1] - kappa[m-1-window]) <= tol*kappa[m-1]) { break; }
      beta.push_back(b);
      q = w; q /= b;
      aq = aw; aq /= b;
   }
   return s;
}

/// Relative max-norm difference between two sparse matrices.
double RelativeDifference(const SparseMatrix &X, const SparseMatrix &Y)
{
   unique_ptr<SparseMatrix> D(Add(1.0, X, -1.0, Y));
   return D->MaxNorm()/std::max(X.MaxNorm(), real_t(1e-300));
}

} // namespace

int main(int argc, char *argv[])
{
   string mesh_file = HX_DEFAULT_MESH, element = "jm", smoother_name = "macro",
          aux = "exact", compliance = "1";
   int refinements = 2, degree = 1, sweeps = 1, pcg_max = 2000, lanczos_max = 300,
       lanczos_window = 5, seed = 1;
   real_t damping = 1.0, pcg_tol = 1e-8, lanczos_tol = 1e-6;
   real_t tau_inclusions = numeric_limits<real_t>::quiet_NaN();
   bool pcg = true, header = true, check = false;

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh", "Coarse triangle mesh.");
   args.AddOption(&refinements, "-r", "--refinements",
                  "Uniform refinements of the coarse mesh.");
   args.AddOption(&element, "-e", "--element", "Stress element: jm, hz, or aw.");
   args.AddOption(&degree, "-k", "--h1-degree", "Lagrange degree of S_h.");
   args.AddOption(&compliance, "-A", "--compliance",
                  "Compliance in Mandel coordinates (xx, yy, sqrt2 xy): one "
                  "number tau for tau I, or 9 numbers row-major.");
   args.AddOption(&tau_inclusions, "-ti", "--tau-inclusions",
                  "Use tau I on element attribute 2, overriding -A there.");
   args.AddOption(&smoother_name, "-s", "--smoother",
                  "jacobi, or macro (vertex-star patches).");
   args.AddOption(&damping, "-w", "--damping", "Smoother damping factor.");
   args.AddOption(&aux, "-aux", "--auxiliary",
                  "Auxiliary solves: exact (UMFPACK) or gmg (one V-cycle).");
   args.AddOption(&sweeps, "-gs", "--gs-sweeps",
                  "Gauss-Seidel sweeps per multigrid smoothing step.");
   args.AddOption(&pcg, "-pcg", "--pcg", "-no-pcg", "--no-pcg", "Run PCG.");
   args.AddOption(&pcg_tol, "-tol", "--pcg-tol", "PCG relative tolerance.");
   args.AddOption(&pcg_max, "-maxit", "--pcg-max-it", "PCG iteration limit.");
   args.AddOption(&lanczos_max, "-lmaxit", "--lanczos-max-it",
                  "Lanczos step limit (0 disables Lanczos).");
   args.AddOption(&lanczos_tol, "-ltol", "--lanczos-tol",
                  "Stop when kappa changes by at most this (relative) over the "
                  "window (0: run to the step limit).");
   args.AddOption(&lanczos_window, "-lwin", "--lanczos-window",
                  "Lanczos steps over which kappa must settle.");
   args.AddOption(&seed, "-seed", "--seed",
                  "Seed for the load and Lanczos start.");
   args.AddOption(&header, "-header", "--header", "-no-header", "--no-header",
                  "Print the CSV header.");
   args.AddOption(&check, "-check", "--check", "-no-check", "--no-check",
                  "Verify L_Q (Airy part and lower-order terms) and symmetry/positivity of B;"
                  " exit 3 on failure.");
   args.ParseCheck(cerr);

   string stress_name, potential_name;
   if (element == "jm")
   { stress_name = "JM_2D_P1_SplitVertex"; potential_name = "HCT_2D_P3"; }
   else if (element == "hz") { stress_name = "HZ_2D_P3"; potential_name = "Argyris_2D_P5"; }
   else if (element == "aw") { stress_name = "AW_2D_P3"; potential_name = "Argyris_2D_P5"; }
   else { MFEM_ABORT("unknown element " << element); }
   MFEM_VERIFY(smoother_name == "jacobi" || smoother_name == "macro",
               "-s is jacobi or macro");
   MFEM_VERIFY(aux == "exact" || aux == "gmg", "-aux is exact or gmg");
   MFEM_VERIFY(degree >= 1 && refinements >= 0 && sweeps >= 1, "invalid option");
   const DenseMatrix A_compliance = ParseCompliance(compliance);
   const real_t c = A_compliance.Trace()/3;
   const bool separate = !isnan(tau_inclusions);
   DenseMatrix Ai(A_compliance);
   if (separate)
   {
      MFEM_VERIFY(isfinite(tau_inclusions) && tau_inclusions > 0,
                  "Inclusion tau must be finite and positive");
      Ai = 0.0;
      Ai(0,0) = Ai(1,1) = Ai(2,2) = tau_inclusions;
   }
   const bool multigrid = aux == "gmg";

   vector<unique_ptr<Mesh>> meshes;
   meshes.emplace_back(new Mesh(mesh_file.c_str(), 1, 1));
   const int holes = CheckMesh(*meshes[0]);
   MFEM_VERIFY(!separate || meshes[0]->attributes.Find(2) >= 0,
               "Inclusion override requires element attribute 2");
   PWConstCoefficient weight(meshes[0]->attributes.Max());
   weight = c;
   if (separate) { weight(2) = tau_inclusions; }
   cerr << "holes in the domain: " << holes << '\n';
   for (int l = 0; l < refinements; l++)
   {
      meshes.emplace_back(new Mesh(*meshes.back()));
      meshes.back()->UniformRefinement();
   }
   Mesh &mesh = *meshes.back();

   unique_ptr<FiniteElementCollection> stress_fec(
      FiniteElementCollection::New(stress_name.c_str()));
   unique_ptr<FiniteElementCollection> potential_fec(
      FiniteElementCollection::New(potential_name.c_str()));
   H1_FECollection h1_fec(degree, 2);
   FiniteElementSpace stress(&mesh, stress_fec.get());

   BilinearForm system_form(&stress);
   system_form.AddDomainIntegrator(
      new MaterialIntegrator<ComplianceMassIntegrator>(A_compliance, Ai));
   system_form.AddDomainIntegrator(new MatrixDivDivIntegrator);
   Vector b;
   unique_ptr<SparseMatrix> A = AssembleSystem(system_form, pcg ? &b : nullptr,
                                               seed);

   AuxiliaryInverse h1(meshes, h1_fec, 3, multigrid, sweeps,
   [&](FiniteElementSpace &fes) { return AssembleH1(fes, weight); });
   AuxiliaryInverse potential(meshes, *potential_fec, 1, multigrid, sweeps,
                              [&](FiniteElementSpace &fes)
   {
      BilinearForm form(&fes);
      form.AddDomainIntegrator(
         new MaterialIntegrator<ComplianceH2Integrator>(A_compliance, Ai));
      return Assemble(form);
   }, {}, false, separate && element != "jm" ? &weight : nullptr);

   unique_ptr<SparseMatrix> Pi(Interpolation(h1.Finest(), stress,
                                             new IdentityInterpolator));
   unique_ptr<SparseMatrix> J(Interpolation(potential.Finest(), stress,
                                            new AiryInterpolator));

   unique_ptr<Solver> R;
   if (smoother_name == "jacobi") { R.reset(new JacobiSmoother(*A)); }
   else { R.reset(new StarSmoother(*A, stress)); }
   AdditiveHX B(*R, damping, *Pi, h1.Inverse(), *J, potential.Inverse());

   int failures = 0;
   if (check)
   {
      // The seminorm part of L_Q must equal J^T M_A J, and the Airy image must
      // be divergence free.
      FiniteElementSpace &Q = potential.Finest();
      BilinearForm mass_form(&stress), div_form(&stress), airy_form(&Q);
      // Independently check the elementwise assembly using domain markers.
      Array<int> structure(mesh.attributes.Max()), inclusions(mesh.attributes.Max());
      structure = 1;
      inclusions = 0;
      if (separate)
      {
         structure[1] = 0;
         inclusions[1] = 1;
         mass_form.AddDomainIntegrator(new ComplianceMassIntegrator(Ai), inclusions);
      }
      mass_form.AddDomainIntegrator(new ComplianceMassIntegrator(A_compliance), structure);
      div_form.AddDomainIntegrator(new MatrixDivDivIntegrator);
      airy_form.AddDomainIntegrator(
         new MaterialIntegrator<ComplianceAiryIntegrator>(A_compliance, Ai));
      unique_ptr<SparseMatrix> M(Assemble(mass_form)), D(Assemble(div_form)),
                 airy(Assemble(airy_form));
      unique_ptr<SparseMatrix> expected_system(Add(*M, *D));
      MFEM_VERIFY(RelativeDifference(*expected_system, *A) < 1e-10,
                  "Element assembly differs from the material-weighted system");
      unique_ptr<SparseMatrix> JtMJ(RAP(*J, *M, *J)), DJ(Mult(*D, *J));
      const double airy_error = RelativeDifference(*airy, *JtMJ);
      // D is the div-div matrix. Its kernel is independent of the mass
      // weight. Check D J directly, before J^T amplifies cancellation error.
      const double div_error = DJ->MaxNorm()/(D->MaxNorm()*J->MaxNorm());
      // The HCT and Argyris DOFs give the three affine kernel functions
      // directly. Recovering them by pinning a point in the seminorm solve
      // is ill-conditioned on refined meshes with large jumps.
      const real_t *x0 = mesh.GetVertex(0);
      real_t moments[3] = {0.0, 0.0, 0.0}; // weighted moments of 1, dx^2, dy^2
      const IntegrationRule &quadratic = IntRules.Get(Geometry::TRIANGLE, 2);
      for (int e = 0; e < mesh.GetNE(); e++)
      {
         ElementTransformation &T = *mesh.GetElementTransformation(e);
         for (int q = 0; q < quadratic.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = quadratic.IntPoint(q);
            T.SetIntPoint(&ip);
            Vector X;
            T.Transform(ip, X);
            const real_t w = weight(T.Attribute)*ip.weight*T.Weight();
            moments[0] += w;
            for (int d = 0; d < 2; d++) { moments[d+1] += w*(X(d) - x0[d])*(X(d) - x0[d]); }
         }
      }
      double lower_error = 0.0;
      const SparseMatrix &LQ = potential.FinestOperator();
      for (int j = 0; j < 3; j++)
      {
         Vector phi(Q.GetVSize()), r(phi.Size());
         phi = 0.0;
         Array<int> dofs, vertices;
         for (int v = 0; v < mesh.GetNV(); v++)
         {
            Q.GetVertexDofs(v,dofs);
            phi(dofs[0]) = j ? mesh.GetVertex(v)[j-1] - x0[j-1] : 1.0;
            if (j) { phi(dofs[j]) = 1.0; }
         }
         // The oriented edge normal is (dy,-dx), without normalization.
         for (int e = 0; j && e < mesh.GetNEdges(); e++)
         {
            mesh.GetEdgeVertices(e,vertices);
            Q.GetEdgeInteriorDofs(e,dofs);
            const real_t *a = mesh.GetVertex(vertices[0]);
            const real_t *b = mesh.GetVertex(vertices[1]);
            phi(dofs[0]) = j == 1 ? b[1]-a[1] : a[0]-b[0];
         }
         const real_t exact = moments[j] + (j ? moments[0] : 0.0);
         LQ.Mult(phi, r);
         lower_error = std::max(lower_error, std::abs(double(phi*r) - exact)/exact);
      }
      // B must be symmetric and positive for PCG and Lanczos.
      const Vector x = RandomVector(A->Height(), seed+1),
                   y = RandomVector(A->Height(), seed+2);
      Vector Bx(x.Size()), By(x.Size());
      B.Mult(x, Bx); B.Mult(y, By);
      const double asymmetry = std::abs((y*Bx) - (x*By))/(Bx.Norml2()*y.Norml2());
      cerr << "check: airy form " << airy_error << ", div of airy " << div_error
           << ", H^2 lower-order terms " << lower_error
           << ", asymmetry of B " << asymmetry << ", x^T B x " << (x*Bx) << '\n';
      if (airy_error > 1e-10 || div_error > 1e-10 || lower_error > 1e-6 ||
          asymmetry > 1e-10 || x*Bx <= 0)
      {
         cerr << "check failed\n";
         failures++;
      }
   }

   string pcg_its, pcg_converged;
   if (pcg)
   {
      Vector x(b.Size());
      x = 0.0;
      CGSolver cg;
      cg.SetOperator(*A);
      cg.SetPreconditioner(B);
      cg.SetRelTol(pcg_tol); cg.SetAbsTol(0.0);
      cg.SetMaxIter(pcg_max); cg.SetPrintLevel(-1);
      cg.Mult(b, x);
      pcg_its = to_string(cg.GetNumIterations());
      pcg_converged = to_string(int(cg.GetConverged()));
      if (check && !cg.GetConverged()) { cerr << "PCG did not converge\n"; failures++; }
   }

   ostringstream spectrum;
   if (lanczos_max > 0)
   {
      const Spectrum s = Lanczos(*A, B, lanczos_max, lanczos_tol, lanczos_window,
                                 seed);
      spectrum.precision(8);
      spectrum << s.lo << ',' << s.hi << ',' << s.hi/s.lo << ',' << s.steps;
   }
   else { spectrum << ",,,"; }

   real_t h_min, h_max, kappa_min, kappa_max;
   mesh.GetCharacteristics(h_min, h_max, kappa_min, kappa_max);
   ostringstream A_text;
   for (int i = 0; i < 9; i++) { A_text << (i ? " " : "") << A_compliance(i/3, i%3); }

   if (header)
   {
      cout << "element,mesh,refinements,ne,h_max,degree,compliance,smoother,damping,"
           "aux,gs_sweeps,n_sigma,n_s,n_q,pcg_tol,pcg_its,pcg_converged,"
           "lambda_min,lambda_max,kappa,lanczos_steps,tau_inclusions\n";
   }
   cout << element << ',' << mesh_file << ',' << refinements << ',' << mesh.GetNE()
        << ',' << h_max << ',' << degree << ',' << A_text.str() << ','
        << smoother_name << ',' << damping << ',' << aux << ','
        << (multigrid ? to_string(sweeps) : string()) << ','
        << stress.GetVSize() << ',' << h1.Finest().GetVSize() << ','
        << potential.Finest().GetVSize() << ',' << pcg_tol << ',' << pcg_its << ','
        << pcg_converged << ',' << spectrum.str() << ',';
   if (separate) { cout << tau_inclusions; }
   cout << endl;
   return failures ? 3 : 0;
}
