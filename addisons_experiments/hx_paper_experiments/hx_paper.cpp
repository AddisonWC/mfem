// Stress study on the unit square and the fitted disc. The system is
// (beta sigma, eta) + (div sigma, div eta) with natural boundary conditions.
// A seeded Gaussian load measures PCG iterations. A separate Lanczos run
// estimates the extreme eigenvalues of the preconditioned operator.
#include "hx_common.hpp"
#include <iomanip>
#include <limits>
#include <random>

using namespace mfem;
using namespace std;
using namespace hx;

namespace
{
DenseMatrix Compliance(real_t beta)
{
   MFEM_VERIFY(isfinite(beta) && beta > 0, "Expected a positive finite beta");
   DenseMatrix A(3);
   A = 0.0;
   A(0,0) = A(1,1) = A(2,2) = beta;
   return A;
}

/** Assemble the stress matrix and a Gaussian load with covariance
    equal to that matrix. Independent element loads L_e g_e have covariance
    L_e L_e^T = A_e, so their covariances add under the same signed assembly. */
MatrixPtr AssembleSystem(const BilinearForm &form, Vector &rhs, int seed)
{
   const FiniteElementSpace &fes = *form.FESpace();
   MatrixPtr A(new SparseMatrix(fes.GetVSize()));
   std::mt19937 gen(seed);
   std::normal_distribution<double> normal;
   rhs.SetSize(fes.GetVSize());
   rhs = 0.0;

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

      // Factor in place only after assembling the original element matrix.
      const int n = Ae.Height();
      CholeskyFactors chol(Ae.Data());
      MFEM_VERIFY(chol.Factor(n), "Cholesky failed on stress element " << e);
      be.SetSize(n);
      for (int i = 0; i < n; i++) { be(i) = normal(gen); }
      chol.LMult(n, 1, be.GetData());
      rhs.AddElementVector(vdofs, be);
   }
   A->Finalize();
   return A;
}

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

// Lanczos in the A inner product with two passes of full reorthogonalization.
// Use the same number of steps for every run on a given mesh.
Spectrum Lanczos(const SparseMatrix &A, const Solver &B, int max_steps, int seed)
{
   const int n = A.Height();
   max_steps = std::min(n, max_steps);
   vector<Vector> Q;
   vector<double> alpha, beta;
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
      if (b <= 1e-12*s.hi) { break; } // invariant subspace
      beta.push_back(b);
      q = w; q /= b;
      aq = aw; aq /= b;
   }
   return s;
}

} // namespace

int main(int argc, char *argv[])
{
   string file = HX_DEFAULT_MESH, element = "jm", aux = "gmg";
   int ref = 2, sweeps = 3, maxit = 2000, steps = 700, seed = 1;
   real_t beta = 1, inclusion = numeric_limits<real_t>::quiet_NaN(), tol = 1e-8;

   OptionsParser args(argc, argv);
   args.AddOption(&file, "-m", "--mesh", "Coarse triangle mesh.");
   args.AddOption(&ref, "-r", "--refinements", "Uniform refinements.");
   args.AddOption(&element, "-e", "--element", "Stress element: jm, aw or hz.");
   args.AddOption(&beta, "-A", "--compliance", "Scalar coefficient beta.");
   args.AddOption(&inclusion, "-bi", "--beta-inclusions", "Override beta on material 2.");
   args.AddOption(&aux, "-aux", "--auxiliary", "Auxiliary solver: exact or gmg.");
   args.AddOption(&sweeps, "-gs", "--gs-sweeps", "Gauss-Seidel sweeps per direction.");
   args.AddOption(&tol, "-tol", "--tolerance", "Relative PCG tolerance.");
   args.AddOption(&maxit, "-maxit", "--max-iterations", "PCG iteration limit.");
   args.AddOption(&steps, "-lmaxit", "--lanczos-max-it", "Lanczos steps (0 disables).");
   args.AddOption(&seed, "-seed", "--seed", "Seed for load and Lanczos start.");
   args.ParseCheck(cerr);

   const bool gmg = aux == "gmg";
   MFEM_VERIFY((gmg || aux == "exact") && sweeps > 0, "Invalid auxiliary options");
   MFEM_VERIFY(maxit > 0 && tol > 0 && tol < 1 && steps >= 0, "Invalid solver options");
   auto meshes = Refine(file, ref);
   Mesh &mesh = *meshes.back();
   const bool separate = !isnan(inclusion);
   MFEM_VERIFY(!separate || mesh.attributes.Find(2) >= 0,
               "Inclusion override requires element attribute 2");
   const DenseMatrix C = Compliance(beta);
   const DenseMatrix Ci = Compliance(separate ? inclusion : beta);
   PWConstCoefficient weight(mesh.attributes.Max());
   weight = C.Trace()/3;
   if (separate) { weight(2) = inclusion; }

   Spaces spaces(element);
   FiniteElementSpace stress(&mesh, spaces.stress.get());
   BilinearForm form(&stress);
   form.AddDomainIntegrator(new MaterialIntegrator<ComplianceMassIntegrator>(C, Ci));
   form.AddDomainIntegrator(new MatrixDivDivIntegrator);
   Vector b;
   auto A = AssembleSystem(form, b, seed);

   AuxiliaryInverse h1(meshes, spaces.h1, 3, gmg, sweeps,
      [&](FiniteElementSpace &fes) { return AssembleH1(fes, weight); });
   AuxiliaryInverse potential(meshes, *spaces.potential, 1, gmg, sweeps,
      [&](FiniteElementSpace &fes) { return AssembleH2(fes, C, Ci); },
      {}, false, separate && element != "jm" ? &weight : nullptr);
   auto Pi = Interpolation(h1.Finest(), stress, new IdentityInterpolator);
   auto J = Interpolation(potential.Finest(), stress, new AiryInterpolator);
   StarSmoother smoother(*A, stress);
   AdditiveHX B(smoother, *Pi, h1.Inverse(), *J, potential.Inverse());

   Vector x(b.Size());
   x = 0.0;
   CGSolver cg;
   cg.SetOperator(*A);
   cg.SetPreconditioner(B);
   cg.SetRelTol(tol);
   cg.SetAbsTol(0.0);
   cg.SetMaxIter(maxit);
   cg.SetPrintLevel(-1);
   cg.Mult(b, x);
   if (!cg.GetConverged()) { cerr << "PCG did not converge\n"; return 2; }

   const Spectrum s = Lanczos(*A, B, steps, seed);
   MFEM_VERIFY(!steps || (s.lo > 0 && isfinite(s.hi) && s.hi >= s.lo),
               "Invalid Lanczos estimate");
   cout << "element,aux,refinements,ne,beta,beta_inclusions,n_sigma,n_s,n_q,"
           "pcg_its,lanczos_steps,kappa\n";
   cout << setprecision(12) << element << ',' << aux << ',' << ref << ','
        << mesh.GetNE() << ',' << beta << ',';
   if (separate) { cout << inclusion; }
   cout << ',' << stress.GetVSize() << ',' << h1.Finest().GetVSize() << ','
        << potential.Finest().GetVSize() << ',' << cg.GetNumIterations() << ','
        << s.steps << ',';
   if (steps) { cout << setprecision(8) << s.hi/s.lo; }
   cout << '\n';
   return 0;
}
